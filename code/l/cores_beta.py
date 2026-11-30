"""H's/J's 248 core entries: regime beta, iso-free bases, Lemma L0, pair-outs of K2 components."""
import sys, os, json, random, warnings
warnings.filterwarnings("ignore")
from collections import Counter
from llib import *
from battery2 import isofree
rng = random.Random(8)
CAL = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
agg = Counter(); seen = set()
for rel in ("h/data/cores_excess.jsonl", "h/data/gen_cores_run1.jsonl", "h/data/gen_cores_run2.jsonl", "h/data/survivors.jsonl"):
    for l in open(os.path.join(CAL, rel)):
        r = json.loads(l)
        items = [(bm(A), bm(B)) for A, B in r["items"]]
        key = tuple(sorted(items))
        if key in seen: continue
        seen.add(key)
        fam = Fam(items)
        beta = pc(fam.U) > fam.n
        if not beta: continue
        agg["beta cores"] += 1
        agg["U=X" if fam.U == fam.Xm else "U!=X"] += 1
        deg, comps = tgraph_info(fam)
        k2 = [c for c in comps if len(c) == 2]
        any_iso_ok = False
        for K, O in nsets(fam):
            iso = isofree(fam, K)
            ok = NK_det(fam, K, rng, tries=3) != 0
            if iso:
                agg[("isofree K", ok)] += 1
                any_iso_ok |= ok
                if fam.e == 2 and sorted(O) in [sorted(c) for c in k2]:
                    agg[("K2 pair-out", "U=X" if fam.U == fam.Xm else "U!=X", "PM" if all(v == 1 for v in deg.values()) else "nonPM", ok)] += 1
            else:
                agg[("iso K", ok)] += 1
        agg[("core has working isofree K", any_iso_ok)] += 1
        if not any_iso_ok:
            print("no iso-free K works:", rel, fam.m, "e", fam.e, "|U|", pc(fam.U), "comps", [len(c) for c in comps])
for k in sorted(agg, key=str): print(k, agg[k])
