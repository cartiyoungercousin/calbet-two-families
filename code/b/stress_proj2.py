"""Stress test 2: start from the restricted extremal family on [n], delete a random fraction p,
then greedily add random items on [N].  Independent check; projected rank vs m.
Usage: stress_proj2.py a b N count seed p"""
import sys, json, random, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from check import check, f, calbet_example
from randfam import Fam, to_sets, all_items
from projrank import proj_rank
a, b, N, cnt, seed = map(int, sys.argv[1:6]); p = float(sys.argv[6])
rng = random.Random(seed); pool = all_items(a, b, N)
base = []
for A, B in calbet_example(a, b):
    A = {x - 1 for x in A}; B = {x - 1 for x in B}; T = A & B
    m = lambda L: sum(1 << q for q in L)
    base.append((m(A - T), m(T), m(B - T)))
res = []; bad = 0
for t in range(cnt):
    F = Fam()
    for it in base:
        if rng.random() > p and F.can_add(it): F.add(it)
    order = pool[:]; rng.shuffle(order)
    for it in order:
        if it not in F.items and F.can_add(it): F.add(it)
    fam = to_sets(F.items, N)
    assert check(fam, a, b)[0]
    sup = len(set().union(*[set(A) | set(B) for A, B in fam]))
    nonres = sum(1 for A, B in fam if max(set(A) | set(B)) >= a + b - 2)
    r = proj_rank(fam, a, b, 1, seed=t)
    res.append((len(fam), nonres))
    if r < len(fam):
        bad += 1
        if bad <= 3: json.dump(dict(a=a, b=b, family=fam), open(f"data/projdef_a{a}_b{b}_N{N}_{seed}_{t}.json", "w"))
        print(json.dumps(dict(t=t, m=len(fam), rank=r, support=sup, nonres=nonres)), flush=True)
print(json.dumps(dict(a=a, b=b, N=N, p=p, count=cnt, f=f(a, b), max_m=max(r[0] for r in res), mean_m=sum(r[0] for r in res) / cnt,
                      max_m_nonres=max([r[0] for r in res if r[1]] or [0]), mean_nonres_items=sum(r[1] for r in res) / cnt, rank_deficient=bad)), flush=True)
