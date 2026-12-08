from fastapi.testclient import TestClient
from app.main import app
from app.analysis import network,propagate,enrichment
from app.connectors import Sources
import httpx, asyncio

def test_convergence():
    r=network(['a','b'],[{'source':'a','target':'c'},{'source':'b','target':'c'},{'source':'c','target':'d'}]);assert r['pairs'][0]['jaccard']==1;assert next(n for n in r['nodes'] if n['id']=='c')['reach']==2

def test_conflict():
    assert propagate({'a':1,'b':1},[{'source':'a','target':'c','sign':1},{'source':'b','target':'c','sign':-1}])['c']=='conflicting'

def test_enrichment():
    r=enrichment(['a'],['a','b','c','d'],{'x':['a'],'y':['b']});assert r[0]['p']==.25;assert r[0]['fdr']==.5

def test_demo_and_validation():
    with TestClient(app) as c:
        r=c.post('/api/v1/network',json={'targets':['P00533','P04626'],'mode':'demo'});assert r.status_code==200,r.text;assert r.json()['pairs'][0]['jaccard']==1;assert r.json()['mode']=='demo';assert c.post('/api/v1/network',json={'targets':['invalid']}).status_code==422

def test_mock_connectors(monkeypatch):
    monkeypatch.setenv('OMNIPATH_RESOURCES','Example')
    def handler(req):
        if 'uniprot' in req.url.host:return httpx.Response(200,json={'results':[{'primaryAccession':'P00533','genes':[{'geneName':{'value':'EGFR'}}]}]})
        if 'reactome' in req.url.host:return httpx.Response(200,json=[{'stId':'R-HSA-1','displayName':'example'}])
        if 'omnipath' in req.url.host:return httpx.Response(200,text='source\ttarget\tis_directed\tis_stimulation\tis_inhibition\tsources\nP00533\tP27986\t1\t1\t0\tExample\nP00533\tP31749\t1\t1\t0\tRestricted\n')
        return httpx.Response(200,json={'data':{'target':{'id':'ENSG00000146648'}}})
    async def run():
        async with httpx.AsyncClient(transport=httpx.MockTransport(handler)) as c:
            s=Sources(c);assert (await s.search('EGFR'))[0]['id']=='P00533';assert len(await s.reactome('P00533'))==1;assert len(await s.interactions(['P00533'],'downstream'))==1;assert await s.target('ENSG00000146648')
    asyncio.run(run())
