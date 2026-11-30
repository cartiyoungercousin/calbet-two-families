"""For saturated PM families: number of disjoint mu, number good, and whether bad mu are all
killed by 2-cycles (pairs e,e' in mu with arcs i->j labelled e and j->i labelled e')."""
import sys, random
from icommon import *
from collections import Counter, defaultdict
lim = int(sys.argv[1]) if len(sys.argv) > 1 else 300
fams = load_sat()
random.Random(0).shuffle(fams)
agg = defaultdict(Counter); minfrac = {}
for name, items, a, b in fams[:lim]:
    s = S(items)
    if s.N > 10:
        continue
    mus = pms_avoiding(s.N, s.Ts)
    two = set()
    lab_of = {ij: W for ij, (W, r) in s.arcs.items()}
    for (i, j), W in lab_of.items():
        W2 = lab_of.get((j, i))
        if W2 is not None and not (W & W2):
            two.add(frozenset((W, W2)))
    g = 0; bad2 = 0; badother = 0
    for mu in mus:
        ok = good_mu(s, mu)
        g += ok
        if not ok:
            has2 = any(frozenset((e, f)) in two for e, f in combinations(mu, 2))
            bad2 += has2; badother += (not has2)
    k = (a, b)
    agg[k]["fams"] += 1; agg[k]["mus"] += len(mus); agg[k]["good"] += g
    agg[k]["bad_2cyc"] += bad2; agg[k]["bad_long_only"] += badother
    minfrac[k] = min(minfrac.get(k, 1), g / len(mus))
    agg[k]["min_good"] = min(agg[k].get("min_good", 10**9), g)
for k in agg:
    print(k, dict(agg[k]), "min frac good", round(minfrac[k], 4))
