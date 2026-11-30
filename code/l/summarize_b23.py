"""Summaries of battery2 (iso-free objective) and battery3 (anti-L2) runs; dedupes families and
rewrites each data file with one record per distinct family (keeps the worst record)."""
import sys, json, glob, os
from collections import Counter
for p in sorted(glob.glob("data/b2_*.jsonl")) + sorted(glob.glob("data/b3_*.jsonl")):
    recs = [json.loads(l) for l in open(p)]
    best = {}
    for r in recs:
        key = json.dumps(sorted(map(lambda ab: [sorted(ab[0]), sorted(ab[1])], r["items"])))
        if "bk_good" in r:
            score = len(r["bk_good"])
        else:
            score = len(r["iso_free_good"]) - 1000 * len(r["iso_free_bad"])
        if key not in best or score < best[key][0]:
            best[key] = (score, r)
    fams = [r for _, r in best.values()]
    c = Counter()
    ms = [r["m"] for r in fams]
    for r in fams:
        c["fam"] += 1
        c["generic_nonzero"] += r["generic_nonzero"]
        c["p6"] += r.get("p6", False)
        if "bk_good" in r:
            c["L2 certified (some K)"] += len(r["bk_good"]) > 0
            c["L2 none"] += len(r["bk_good"]) == 0
        else:
            g, b = len(r["iso_free_good"]), len(r["iso_free_bad"])
            c["isofree some K bad"] += b > 0
            c["isofree NO K good"] += (g == 0 and b > 0)
            c["isofree all good"] += b == 0
    with open(p, "w") as fh:
        for r in fams:
            fh.write(json.dumps(r) + "\n")
    print(os.path.basename(p), "m", (min(ms), max(ms)) if ms else None, dict(c))
