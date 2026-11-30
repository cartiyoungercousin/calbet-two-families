"""Independent check of a conjK2 solution: literal validity; generic det M_0(x) at every orientation with
the referee-4 code (4 random GF(2^16) points) and with agent I's m0test (its own field)."""
import sys, os, json, random
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "referee4"))
from r4lib import Fam, det, rnd, valid
import itools
itools.partner = lambda fam, u: u ^ 1
from itools import M0, pair
rng = random.Random(8)
recs = [r for r in json.load(open(sys.argv[1])) if r["sol"]]
for r in recs[:int(sys.argv[2]) if len(sys.argv) > 2 else 99]:
    F = r["sol"]; fam = Fam(F); N = 12
    bad = []
    for x in range(N):
        K = [w for w in range(N) if w not in (x, x ^ 1)]
        if not any(det(M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, w ^ 1): rnd(rng) for w in K})[0]) for _ in range(4)):
            bad.append(x)
    Ts = sorted({tuple(sorted(set(A) & set(B))) for A, B in F})
    print("m", fam.m, "valid", valid(fam), "T-pairs present", Ts, "D' fails at", bad)
