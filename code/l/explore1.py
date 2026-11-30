import sys, time, random
from llib import *
from gen_l import *
a,b,e,kind,seed,reps = int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],int(sys.argv[5]),int(sys.argv[6])
rng = random.Random(seed)
N = a+b-2+e
t0=time.time()
for r in range(reps):
    items = greedy_family(a,b,N,rng,tgraph=kind)
    fam = Fam(items); assert valid(items)
    g = generic_det(fam, rng)
    fails = []; tot=0
    for K,O in nsets(fam):
        tot+=1
        if NK_det(fam,K,rng)==0: fails.append(O)
    deg,comps = tgraph_info(fam)
    print(r, "m",fam.m,"f",f_ab(a,b),"N",fam.N,"|U|",pc(fam.U),"comps",[len(c) for c in comps],"gen",g!=0,"NKfail",len(fails),"/",tot, fails[:6], "p6",p6_pair(items) is not None, round(time.time()-t0,1), flush=True)
