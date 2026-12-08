import asyncio, os, re, time
from collections import OrderedDict
from contextlib import asynccontextmanager
from typing import Literal
import httpx
from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import JSONResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field, field_validator
from .connectors import Sources
from .analysis import network, propagate, enrichment

@asynccontextmanager
async def lifespan(app):
    async with httpx.AsyncClient(timeout=20,follow_redirects=False,headers={'User-Agent':'PathwayNexus-research-prototype/0.1'}) as client:
        app.state.sources=Sources(client); yield
app=FastAPI(title='Pathway Nexus',version='0.1.0',lifespan=lifespan)
limits=OrderedDict(); slots=asyncio.Semaphore(3)
@app.middleware('http')
async def guard(request:Request,call_next):
    if request.url.path.startswith('/api/'):
        key=request.client.host if request.client else 'unknown'; now=time.monotonic(); start,count=limits.get(key,(now,0))
        if now-start>60: start,count=now,0
        limits[key]=(start,count+1); limits.move_to_end(key)
        if len(limits)>4096: limits.popitem(last=False)
        if count>=60: return JSONResponse({'detail':'Rate limit exceeded'},429)
        if request.method=='POST':
            body=bytearray()
            async for chunk in request.stream():
                body.extend(chunk)
                if len(body)>1_000_000: return JSONResponse({'detail':'Request too large'},413)
            request._body=bytes(body)
    return await call_next(request)

class Input(BaseModel):
    targets:list[str]=Field(min_length=1,max_length=10)
    direction:Literal['upstream','downstream']='downstream'
    depth:int=Field(default=2,ge=1,le=3)
    mode:Literal['live','demo']='live'
    @field_validator('targets')
    @classmethod
    def validate_ids(cls,v):
        if any(not re.fullmatch('[A-Z0-9]{6,10}',x) for x in v) or len(set(v))!=len(v): raise ValueError('Select unique UniProt accessions')
        return v

@app.get('/api/v1/health')
def health(): return {'status':'ok','omnipath_configured':bool(os.getenv('OMNIPATH_RESOURCES')),'version':'0.1.0'}
@app.get('/api/v1/entities/search')
async def search(q:str):
    try:
        async with slots: return await app.state.sources.search(q)
    except ValueError as e: raise HTTPException(422,str(e))
    except Exception as e:
        import logging
        logging.getLogger("uvicorn.error").exception(
            "UniProt connector failed"
        )
        raise HTTPException(
            status_code=502,
            detail="UniProt connector failed. Check backend logs."
        ) from e
@app.get('/api/v1/target/{ens}')
async def target(ens:str):
    if not re.fullmatch('ENSG[0-9]{11}',ens): raise HTTPException(422,'Ensembl gene ID required')
    try:
        async with slots: return await app.state.sources.target(ens)
    except Exception: raise HTTPException(502,'Open Targets unavailable')
@app.post('/api/v1/network')
async def analyse(p:Input):
    edges=[]; warnings=[]; pathways={}; truncated=False
    if p.mode=='demo':
        fixture=[('P00533','P27986',1),('P04626','P27986',1),('P27986','P31749',1),('P31749','P42345',1)]
        labels=dict(P00533='EGFR',P04626='ERBB2',P27986='PIK3R1',P31749='AKT1',P42345='MTOR')
        all_edges=[dict(source=a,target=b,sign=s,source_label=labels[a],target_label=labels[b],provider='SYNTHETIC DEMO',references='',resources=[]) for a,b,s in fixture]
        warnings=['Synthetic example, not scientific evidence.']
    else: all_edges=None
    frontier=set(p.targets); seen=set(frontier); unique={}
    async with slots:
        if p.mode=='live':
            for t in p.targets:
                try: pathways[t]=await app.state.sources.reactome(t)
                except Exception: warnings.append(f'Reactome unavailable for {t}')
        for _ in range(p.depth):
            if not frontier: break
            if len(frontier)>100: truncated=True; break
            try:
                batch=await app.state.sources.interactions(sorted(frontier),p.direction) if all_edges is None else [e for e in all_edges if e['source' if p.direction=='downstream' else 'target'] in frontier]
            except Exception as e: warnings.append(str(e) if isinstance(e,RuntimeError) else 'OmniPath request failed'); break
            nxt=set()
            for e in batch:
                a,b=e['source'],e['target']; key=(a,b,e['sign'])
                if len(unique)>=1000 or len(seen|nxt|{a,b})>500: truncated=True; break
                unique[key]=e; nxt.add(b if p.direction=='downstream' else a)
            frontier=nxt-seen; seen|=nxt
            if truncated: break
    edges=list(unique.values()); result=network(p.targets,edges,p.direction,p.depth)
    return dict(**result,mode=p.mode,pathways=pathways,warnings=warnings,truncated=truncated,complete=not warnings and not truncated,direction=p.direction,depth=p.depth,targets=p.targets)
class Enrich(BaseModel):
    genes:list[str]=Field(max_length=20000); background:list[str]=Field(max_length=50000); pathways:dict[str,list[str]]
@app.post('/api/v1/enrichment')
def enrich(p:Enrich):
    if len(p.pathways)>2000: raise HTTPException(422,'Too many gene sets')
    try:return enrichment(p.genes,p.background,p.pathways)
    except ValueError as e:raise HTTPException(422,str(e))
class Perturb(BaseModel):
    seeds:dict[str,Literal[-1,1]]; edges:list[dict]=Field(max_length=1000); depth:int=Field(ge=1,le=3,default=3)
@app.post('/api/v1/perturbation')
def perturb(p:Perturb):
    if not 1<=len(p.seeds)<=10 or any(not {'source','target','sign'}<=e.keys() or not isinstance(e['source'],str) or not isinstance(e['target'],str) or e['sign'] not in (-1,0,1) for e in p.edges): raise HTTPException(422,'Invalid signed graph')
    return {'status':'experimental','states':propagate(p.seeds,p.edges,p.depth),'limitation':'Signed reachability only; no dose, tissue or clinical prediction'}
if os.path.isdir('static'): app.mount('/',StaticFiles(directory='static',html=True),name='frontend')
