import sys, time, random, warnings
warnings.filterwarnings("ignore")
from llib import *
from gen_l import *
a,b,e,kind,seed,reps = int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],int(sys.argv[5]),int(sys.argv[6])
rng = random.Random(seed)
N = a+b-2+e
for r in range(reps):
    items = greedy_family(a,b,N,rng,tgraph=kind)
    fam = Fam(items); assert valid(items)
    g = generic_det(fam, rng)
    good=[]; tot=0
    for K,O in nsets(fam):
        tot+=1
        if NK_det(fam,K,rng)!=0: good.append(O)
    deg,comps = tgraph_info(fam)
    Tl=[tuple(el(P)) for P in fam.Tset]
    print(r,"m",fam.m,"T",Tl,"gen",g!=0,"good",good, flush=True)
