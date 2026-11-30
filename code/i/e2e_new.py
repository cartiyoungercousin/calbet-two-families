"""End-to-end (referee field + rmat) Theorem D' checks on fresh (6,9) and (7,8) saturated families."""
import os, random, sys
import icommon
from icommon import *
icommon.SAT = os.path.join(IHERE, "data", "new_sat.jsonl")
from e2e_full import check
rng = random.Random(21)
fams = [f for f in icommon.load_sat() if (f[2], f[3]) in ((6, 9), (7, 8))]
sel = random.Random(5).sample(fams, int(sys.argv[1]))
ok = 0
for name, items, a, b in sel:
    s = S(items); x = rng.randrange(s.N)
    r = any(check(s, items, a, b, x, rng) for _ in range(2)); ok += r
    print(name, a, b, s.m, "x", x, r, flush=True)
print("ok", ok, "of", len(sel))
