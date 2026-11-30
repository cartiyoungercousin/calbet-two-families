"""Greedy growth of a family keeping D' failure at both orientations of P0 = {0,1} (generic, referee-4).
mode=ab: only add alpha/beta items of P0;  mode=any: any compatible item.  Stops when nothing can be added
(or after a budget).  usage: growKeep.py a b in.json(extendK list) idx mode seed budget"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd
import itools
itools.partner = lambda fam, u: u ^ 1
from itools import M0, pair
from pmlib import items, pm, bad
from famstats import stats
a, b, fn, idx, mode, seed, budget = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5], int(sys.argv[6]), int(sys.argv[7])
N = a + b - 1; PMs = set(pm(N)); rng = random.Random(seed)
ok = lambda i, j: not bad(i[0], j[1], PMs) and not bad(j[0], i[1], PMs)
def cls(A, B):
    if A & B == frozenset((0, 1)): return "Pi"
    if 0 in A - B and 1 in B - A: return "al"
    if 0 in B - A and 1 in A - B: return "be"
    return "o"
def fails(F, x):
    fam = Fam([[sorted(A), sorted(B)] for A, B in F]); K = [w for w in range(N) if w not in (x, x ^ 1)]
    return not any(det(M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, w ^ 1): rnd(rng) for w in K})[0]) for _ in range(2))
F = [(frozenset(A), frozenset(B)) for A, B in json.load(open(fn))[idx]["family"]]
assert fails(F, 0) and fails(F, 1)
pool = [(A, B) for A, B, t, r in items(a, b) if (mode == "any" or cls(A, B) in ("al", "be"))]
rng.shuffle(pool); tried = 0
for q in pool:
    if tried >= budget: break
    if q in F or not all(ok(q, c) for c in F): continue
    tried += 1
    G = F + [q]
    if cls(*q) == "o" or (fails(G, 0) and fails(G, 1)):
        F = G
fam = Fam([[sorted(A), sorted(B)] for A, B in F])
good = []
for x in range(N):
    K = [w for w in range(N) if w not in (x, x ^ 1)]
    good.append(any(det(M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, w ^ 1): rnd(rng) for w in K})[0]) for _ in range(3)))
st = stats([[sorted(A), sorted(B)] for A, B in F], N)
st["Dp_ok"] = [x for x in range(N) if good[x]]
print(json.dumps(st))
json.dump([dict(family=[[sorted(A), sorted(B)] for A, B in F], **st)], open(f"logs/growKeep_{a}_{b}_{mode}_s{seed}.json", "w"))
