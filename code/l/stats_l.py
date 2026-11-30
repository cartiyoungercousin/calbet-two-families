"""Battery statistics: generic det M (fresh draws, this field), pair-out / iso-free N_K, T-merge, P6."""
import sys, json, random, warnings
warnings.filterwarnings("ignore")
from collections import Counter
from llib import *
from tmerge import tmerge_pairs
from battery2 import isofree
rng = random.Random(2026)
tot = Counter()
for p in sys.argv[1:]:
    c = Counter(); ms = []; ratio = 0.0
    seen = set()
    for l in open(p):
        r = json.loads(l)
        items = [(bm(A), bm(B)) for A, B in r["items"]]
        key = tuple(sorted(items))
        if key in seen: continue
        seen.add(key)
        assert valid(items)
        fam = Fam(items)
        c["fam"] += 1; ms.append(fam.m); ratio = max(ratio, fam.m / f_ab(fam.a, fam.b))
        g = generic_det(fam, rng, tries=3)
        c["generic_nonzero"] += g != 0
        if g == 0: print("GENERIC ZERO", p, fam.m, flush=True)
        deg, comps = tgraph_info(fam)
        pm = all(v == 1 for v in deg.values())
        c["PM" if pm else "nonPM"] += 1
        iso_ok = iso_tot = 0
        for K, O in nsets(fam):
            if isofree(fam, K):
                iso_tot += 1
                iso_ok += NK_det(fam, K, rng, tries=3) != 0
        c["isofree_all_ok" if iso_ok == iso_tot else ("isofree_some_ok" if iso_ok else "isofree_none_ok")] += 1
        c["has_isofree"] += iso_tot > 0
        c["Tmerge"] += bool(tmerge_pairs(items))
        c["p6"] += p6_pair(items) is not None
    print(p.split("/")[-1], "m", (min(ms), max(ms)) if ms else None, "max m/f %.3f" % ratio, dict(c), flush=True)
    tot.update(c)
print("TOTAL", dict(tot))
