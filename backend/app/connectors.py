"""Fixed-host connectors; no user-supplied URLs. External contracts require live smoke tests."""
import csv, io, os, re
from datetime import datetime, timezone
import httpx

class Sources:
    def __init__(self, client): self.client=client
    async def get(self,url,**params):
        r=await self.client.get(url,params=params); r.raise_for_status(); return r
        async def search(self, q):
            q = q.strip()

        if not re.fullmatch(r'[A-Za-z0-9_. -]{1,100}', q):
            raise ValueError(
                'Use a symbol, accession or plain protein name'
            )

        accession_pattern = (
            r'(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|'
            r'[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})'
        )

        if re.fullmatch(accession_pattern, q.upper()):
            term = f'(accession:{q.upper()} OR gene_exact:{q})'
        elif ' ' in q:
            term = f'protein_name:"{q}"'
        else:
            term = f'gene_exact:{q}'

        url = 'https://rest.uniprot.org/uniprotkb/search'
        query = f'({term}) AND organism_id:9606'

        # Prioritise manually reviewed human proteins.
        r = await self.get(
            url,
            query=f'{query} AND reviewed:true',
            format='json',
            size=15
        )

        results = r.json().get('results', [])

        # Retrieve unreviewed records if no reviewed match exists.
        if not results:
            r = await self.get(
                url,
                query=query,
                format='json',
                size=15
            )
            results = r.json().get('results', [])

        out = []

        for x in results:
            accession = x['primaryAccession']
            genes = x.get('genes', [])

            symbol = (
                genes[0].get('geneName', {}).get(
                    'value', accession
                )
                if genes else accession
            )

            ens = sorted({
                p['value'].split('.')[0]
                for y in x.get('uniProtKBCrossReferences', [])
                if y.get('database') == 'Ensembl'
                for p in y.get('properties', [])
                if p.get('key') == 'GeneId'
            })

            out.append({
                'id': accession,
                'label': symbol,
                'ensembl': ens,
                'reviewed': x.get(
                    'entryType', ''
                ).startswith('UniProtKB reviewed'),
                'description': x.get(
                    'proteinDescription', {}
                ),
                'source': 'UniProt',
                'url': (
                    'https://www.uniprot.org/uniprotkb/'
                    + accession
                )
            })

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
