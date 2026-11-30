"""[variant: start from only-x-failing configurations] Take a both-orientations-failing |Pi|=1 configuration (conjK solution) and try every compatible second
Pi item q (T = P): does D' still fail at both orientations (generic, referee-4)?   usage: addq.py a b"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd
import itools
itools.partner = lambda fam, u: u ^ 1
from itools import M0, pair
from pmlib import items, pm, bad
a, b = int(sys.argv[1]), int(sys.argv[2]); N = a + b - 1; PMs = set(pm(N)); rng = random.Random(5)
ok = lambda i, j: not bad(i[0], j[1], PMs) and not bad(j[0], i[1], PMs)
def fails(F, x):
    fam = Fam([[sorted(A), sorted(B)] for A, B in F]); K = [w for w in range(N) if w not in (x, x ^ 1)]
    return not any(det(M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, w ^ 1): rnd(rng) for w in K})[0]) for _ in range(3))
for r in json.load(open(f"logs/conjK_{a}_{b}_cpsat_only0_gen.json")):
    if not r["sol"]: continue
    C = [(frozenset(A), frozenset(B)) for A, B in [r["p"]] + r["sol"]]
    qs = [(A, B) for A, B, t, rr in items(a, b) if t == 0 and (A, B) != C[0] and all(ok((A, B), c) for c in C)]
    both = [q for q in qs if fails(C + [q], 0) and fails(C + [q], 1)]
    print("config m", len(C), "compatible q", len(qs), "still failing both:", len(both), flush=True)
