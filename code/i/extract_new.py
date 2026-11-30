"""Saturated PM families among the fresh adversarial ones (data/new_adv_*.jsonl) -> data/new_sat.jsonl"""
import glob, json, os
from icommon import *
from collections import Counter
c = Counter()
with open(os.path.join(IHERE, "data", "new_sat.jsonl"), "w") as fo:
    for p in sorted(glob.glob(os.path.join(IHERE, "data", "new_adv_*.jsonl"))):
        for name, items, a, b in load_set(p):
            s = S(items)
            if not is_pm(s):
                continue
            k = "sat" if saturated(s) else "free"; c[(a, b, k)] += 1
            if k == "sat":
                fo.write(json.dumps(dict(name=name, a=a, b=b, m=s.m, family=[[elems(A), elems(B)] for A, B in items])) + "\n")
print(sorted(c.items()))
