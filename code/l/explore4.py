import sys, time, random, warnings
warnings.filterwarnings("ignore")
from llib import *
from gen_l import *
import networkx as nx
from collections import Counter
a,b,e,kind,seed,reps = int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],int(sys.argv[5]),int(sys.argv[6])
rng = random.Random(seed)
N = a+b-2+e
agg=Counter()
for r in range(reps):
    items = greedy_family(a,b,N,rng,tgraph=kind)
    fam = Fam(items)
    Tg=nx.Graph(); Tg.add_edges_from([tuple(el(P)) for P in fam.Tset])
    for K,O in nsets(fam):
        H=Tg.subgraph(el(K))
        nu=len(nx.max_weight_matching(H,maxcardinality=True))
        iso=sum(1 for u in el(K) if H.degree(u)==0)
        adj = Tg.has_edge(*O) if e==2 else None
        ok = NK_det(fam,K,rng)!=0
        key=(nu==fam.n//2, iso, adj)
        agg[key+(ok,)]+=1
for k in sorted(agg): print(k, agg[k])
