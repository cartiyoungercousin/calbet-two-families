"""Stress test: random greedy valid families on [N]; independent check; projected rank vs m.
Usage: stress_proj.py a b N count seed"""
import sys, json, random, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from check import check, f
from randfam import greedy, to_sets, all_items
from projrank import proj_rank
a, b, N, cnt, seed = map(int, sys.argv[1:6])
rng = random.Random(seed); pool = all_items(a, b, N) if N <= 10 else None
sizes = []; bad = 0
for t in range(cnt):
    fam = to_sets(greedy(a, b, N, rng, tries=3000, cands=pool), N)
    ok = check(fam, a, b)[0]; assert ok
    sup = len(set().union(*[set(A) | set(B) for A, B in fam]))
    r = proj_rank(fam, a, b, 1, seed=t)
    sizes.append(len(fam))
    if r < len(fam):
        bad += 1
        if bad <= 3: json.dump(dict(a=a, b=b, family=fam), open(f"data/projdef_a{a}_b{b}_N{N}_{seed}_{t}.json", "w"))
        print(json.dumps(dict(t=t, m=len(fam), rank=r, support=sup)), flush=True)
print(json.dumps(dict(a=a, b=b, N=N, count=cnt, f=f(a, b), max_m=max(sizes), mean_m=sum(sizes) / len(sizes), rank_deficient=bad)), flush=True)
