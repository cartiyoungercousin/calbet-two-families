"""Basic statistics of the saturated PM families."""
import sys, random
from icommon import *
from collections import Counter, defaultdict
fams = load_sat()
rng = random.Random(1)
agg = defaultdict(Counter)
for name, items, a, b in fams:
    s = S(items); key = (a, b)
    agg[key]["fams"] += 1
    agg[key]["R=X"] += (len(s.R) == s.N)
    mult = [len(s.lab[e]) for e in nonT_pairs(s)]
    agg[key]["minmult"] = min(agg[key].get("minmult", 99), min(mult))
    agg[key]["m_min"] = min(agg[key].get("m_min", 999), s.m)
    agg[key]["m_max"] = max(agg[key].get("m_max", 0), s.m)
    # arcs with |W|=2 fraction
    agg[key]["arcs"] += len(s.arcs); agg[key]["pairs"] += s.m * (s.m - 1)
for k, v in sorted(agg.items()):
    print(k, dict(v))
