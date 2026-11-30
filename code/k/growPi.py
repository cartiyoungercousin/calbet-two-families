"""Greedily add Pi items q (T = P0) to a both-failing |Pi|=1 configuration while D' keeps failing at both
orientations of P0 (generic, referee-4).  Reports how large t_P0 can get.  usage: growPi.py a b idx seed"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd
import itools
itools.partner = lambda fam, u: u ^ 1
from itools import M0, pair
from pmlib import items, pm, bad
a, b, idx, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
N = a + b - 1; PMs = set(pm(N)); rng = random.Random(seed)
ok = lambda i, j: not bad(i[0], j[1], PMs) and not bad(j[0], i[1], PMs)
def fails(F, x):
    fam = Fam([[sorted(A), sorted(B)] for A, B in F]); K = [w for w in range(N) if w not in (x, x ^ 1)]
    return not any(det(M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, w ^ 1): rnd(rng) for w in K})[0]) for _ in range(2))
recs = [r for r in json.load(open(f"logs/conjK_{a}_{b}_cpsat_gen.json")) if r["sol"]]
r = recs[idx]
C = [(frozenset(A), frozenset(B)) for A, B in [r["p"]] + r["sol"]]
qs = [(A, B) for A, B, t, rr in items(a, b) if t == 0]
rng.shuffle(qs)
for q in qs:
    if q in C or not all(ok(q, c) for c in C): continue
    if fails(C + [q], 0) and fails(C + [q], 1):
        C.append(q)
tP = sum(1 for A, B in C if A & B == frozenset((0, 1)))
print("t_P0 reached", tP, "config size", len(C), flush=True)
json.dump([[sorted(A), sorted(B)] for A, B in C], open(f"logs/growPi_{a}_{b}_{idx}_s{seed}.json", "w"))
