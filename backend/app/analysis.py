import networkx as nx
from scipy.stats import hypergeom

def network(targets,edges,direction='downstream',depth=3):
    g=nx.DiGraph(); g.add_nodes_from(targets); g.add_edges_from((e['source'],e['target']) for e in edges)
    walk=g if direction=='downstream' else g.reverse(copy=False)
    sets={t:set(nx.single_source_shortest_path_length(walk,t,cutoff=depth))-{t} for t in targets}
    central=nx.betweenness_centrality(g); labels={t:t for t in targets}
    for e in edges:
        labels[e['source']]=e.get('source_label',e['source']); labels[e['target']]=e.get('target_label',e['target'])
    nodes=[dict(id=v,label=labels[v],seed=v in targets,reach=sum(v in s for s in sets.values()),convergence=sum(v in s for s in sets.values())/len(targets),betweenness=central[v],degree=g.degree(v)) for v in g]
    pairs=[]
    for i,a in enumerate(targets):
        for b in targets[i+1:]:
            u=sets[a]|sets[b]; pairs.append(dict(a=a,b=b,shared=sorted(sets[a]&sets[b]),jaccard=len(sets[a]&sets[b])/len(u) if u else None))
    return dict(nodes=nodes,edges=edges,pairs=pairs)

def propagate(seeds,edges,depth=3):
    # Bounded signed reachability, not kinetic simulation. Conflicting paths preserved.
    states={k:{v} for k,v in seeds.items()}; frontier={(k,v) for k,v in seeds.items()}; seen=set(frontier)
    for _ in range(depth):
        nxt={(e['target'],s*e['sign']) for a,s in frontier for e in edges if e['source']==a and e['sign'] in (-1,1)}-seen
        for a,s in nxt: states.setdefault(a,set()).add(s)
        seen|=nxt; frontier=nxt
    return {k:'conflicting' if len(v)>1 else 'activation' if 1 in v else 'inhibition' for k,v in states.items()}

def enrichment(genes,background,pathways):
    bg=set(background); hits=set(genes)&bg
    if not bg or not hits: raise ValueError('Nonempty measured background and mapped hits required')
    rows=[]
    for name,members in pathways.items():
        m=set(members)&bg; k=len(m&hits)
        if m: rows.append(dict(pathway=name,overlap=k,size=len(m),p=float(hypergeom.sf(k-1,len(bg),len(m),len(hits)))))
    rows.sort(key=lambda x:x['p']); prev=1.; n=len(rows)
    for i in range(n-1,-1,-1):
        prev=min(prev,rows[i]['p']*n/(i+1)); rows[i]['fdr']=prev
    return rows
