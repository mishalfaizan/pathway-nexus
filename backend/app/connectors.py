"""Fixed-host connectors; no user-supplied URLs. External contracts require live smoke tests."""
import csv, io, os, re
from datetime import datetime, timezone
import httpx

class Sources:
    def __init__(self, client): self.client=client
    async def get(self,url,**params):
        r=await self.client.get(url,params=params); r.raise_for_status(); return r
    async def search(self,q):
        if not re.fullmatch(r'[A-Za-z0-9_. -]{1,100}',q): raise ValueError('Use a symbol, accession or plain protein name')
        term=f'(gene_exact:{q} OR accession:{q})' if ' ' not in q else f'protein_name:"{q}"'
        r=await self.get('https://rest.uniprot.org/uniprotkb/search',query=f'{term} AND organism_id:9606',format='json',size=15,fields='accession,gene_names,protein_name,reviewed,xref_ensembl')
        out=[]
        for x in r.json().get('results',[]):
            genes=x.get('genes',[]); symbol=genes[0].get('geneName',{}).get('value',x['primaryAccession']) if genes else x['primaryAccession']
            ens=sorted({p['value'] for y in x.get('uniProtKBCrossReferences',[]) if y.get('database')=='Ensembl' for p in y.get('properties',[]) if p.get('key')=='GeneId'})
            out.append(dict(id=x['primaryAccession'],label=symbol,ensembl=ens,reviewed=x.get('entryType','').startswith('UniProtKB reviewed'),description=x.get('proteinDescription',{}),source='UniProt',url='https://www.uniprot.org/uniprotkb/'+x['primaryAccession']))
        return out
    async def reactome(self,accession):
        r=await self.get(f'https://reactome.org/ContentService/data/mapping/UniProt/{accession}/pathways')
        return [dict(id=x.get('stId'),label=x.get('displayName'),url='https://reactome.org/content/detail/'+x.get('stId',''),source='Reactome',relation='pathway membership') for x in r.json() if x.get('stId','').startswith('R-HSA-')]
    async def interactions(self,ids,direction):
        # Conservative license filter; explicit deployment opt-in and resource allowlist.
        allowed={x.strip() for x in os.getenv('OMNIPATH_RESOURCES','').split(',') if x.strip()}
        if not allowed: raise RuntimeError('OmniPath disabled until resource licences are reviewed and OMNIPATH_RESOURCES configured')
        params=dict(organisms=9606,datasets='omnipath',genesymbols='yes',fields='sources,references',license='commercial',resources=','.join(sorted(allowed)),format='tsv')
        params['sources' if direction=='downstream' else 'targets']=','.join(ids)
        r=await self.get('https://omnipathdb.org/interactions',**params)
        out=[]
        for x in csv.DictReader(io.StringIO(r.text),delimiter='\t'):
            a,b=x.get('source'),x.get('target'); resources=set(x.get('sources','').split(';'))
            if not a or not b or x.get('is_directed')!='1' or not resources or not resources.issubset(allowed): continue
            if (a if direction=='downstream' else b) not in ids: continue
            pos=x.get('is_stimulation')=='1'; neg=x.get('is_inhibition')=='1'
            out.append(dict(source=a,target=b,source_label=x.get('source_genesymbol',a),target_label=x.get('target_genesymbol',b),sign=0 if pos==neg else 1 if pos else -1,provider='OmniPath',resources=sorted(resources),references=x.get('references',''),url='https://omnipathdb.org/',retrieved_at=datetime.now(timezone.utc).isoformat()))
        return out
    async def target(self,ens):
        query='query Target($id:String!){target(ensemblId:$id){id approvedSymbol associatedDiseases(page:{index:0,size:20}){count rows{score disease{id name}}}}}'
        r=await self.client.post('https://api.platform.opentargets.org/api/v4/graphql',json={'query':query,'variables':{'id':ens}}); r.raise_for_status(); data=r.json()
        if data.get('errors'): raise RuntimeError(str(data['errors'])[:300])
        return data.get('data',{}).get('target')
