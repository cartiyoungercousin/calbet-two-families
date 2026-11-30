import sys, time, random, warnings
warnings.filterwarnings("ignore")
from llib import *
from gen_l import *
import networkx as nx
a,b,e,kind,seed,reps = int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],int(sys.argv[5]),int(sys.argv[6])
rng = random.Random(seed)
N = a+b-2+e
from collections import Counter
agg=Counter()
for r in range(reps):
    items = greedy_family(a,b,N,rng,tgraph=kind)
    fam = Fam(items); assert valid(items)
    g = generic_det(fam, rng)
    row=Counter()
    for K,O in nsets(fam):
        Gr=nx.Graph(); Gr.add_nodes_from(el(K)); Gr.add_edges_from([tuple(el(P)) for P in fam.Tset if P&~K==0])
        nu=len(nx.max_weight_matching(Gr,maxcardinality=True))
        ok = NK_det(fam,K,rng)!=0
        row[(nu==fam.n//2, ok)]+=1
    agg.update(row)
    print(r,"m",fam.m,"gen",g!=0,dict(row),flush=True)
print(dict(agg))
