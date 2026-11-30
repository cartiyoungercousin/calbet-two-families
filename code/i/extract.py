"""Extract all saturated PM families (G's sets pm, cex, pmnodisj, adv_pm_only) to data/sat.jsonl."""
import json, os
from icommon import *
from collections import Counter
sets = ["pm", "cex", "pmnodisj", os.path.join(HERE, "..", "g", "data", "adv_pm_only.jsonl")]
c = Counter(); n = 0
with open(SAT, "w") as fo:
    for w in sets:
        for name, items, a, b in load_set(w):
            s = S(items)
            if not is_pm(s):
                c["nonpm"] += 1; continue
            if not saturated(s):
                c["free"] += 1; continue
            c[(a, b)] += 1; n += 1
            fo.write(json.dumps(dict(name=name, a=a, b=b, m=s.m, family=[[elems(A), elems(B)] for A, B in items])) + "\n")
print(n, dict(c))
