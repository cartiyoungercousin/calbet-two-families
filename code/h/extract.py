"""Agent H: extract the cores with excess >= 2 or with non-U points from agent F's reduce logs."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__))
F = os.path.join(HERE, "..", "f", "logs")
seen = set(); out = []
for fn in ["reduce_small.jsonl", "reduce_hard.jsonl", "reduce_np1pm_full.jsonl"]:
    for l in open(os.path.join(F, fn)):
        r = json.loads(l)
        for t, c in enumerate(r["cores"]):
            if c["excess"] == 1 and c["nonU"] == 0:
                continue
            key = tuple(sorted((tuple(A), tuple(B)) for A, B in c["items"]))
            if key in seen: continue
            seen.add(key)
            c["name"] = f"{fn}:{r['name']}/core{t}"
            out.append(c)
with open(os.path.join(HERE, "data", "cores_excess.jsonl"), "w") as fo:
    for c in out: fo.write(json.dumps(c) + "\n")
from collections import Counter
print(len(out), Counter((c["a"], c["b"], c["excess"], c["nonU"]) for c in out))
print("max m", max(c["m"] for c in out))
