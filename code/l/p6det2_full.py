"""Both-null degeneration on FULL families (o-items present): leading order vs |Pi|, and whether
lead = pred * prod_{o} (eps^0 diagonal of o-items)."""
import sys, json, random, warnings
warnings.filterwarnings("ignore")
from collections import Counter
from p6det2 import *
rng = random.Random(23)
agg = Counter(); lim = int(sys.argv[1])
for p in sys.argv[2:]:
    cnt = 0
    for l in open(p):
        r = json.loads(l)
        fam = Fam([(bm(A), bm(B)) for A, B in r["items"]])
        if fam.e != 2 or fam.m > 90: continue
        for P in fam.Tset:
            x, y = el(P)
            res = test_family(fam, x, y, rng)
            agg[("order-|Pi|", res["order"] - res["Pi"] if res["order"] is not None else None)] += 1
            cnt += 1
        if cnt >= lim: break
    print(p, dict(sorted(agg.items(), key=str)), flush=True)
