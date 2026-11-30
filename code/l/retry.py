"""Retry repair.chain with fresh seeds until the endpoint is O1 or Q# (not Hole 1 / stuck)."""
import sys, json, random, time
from llib import bm
import repair
path, ln, secs, tries, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
items = [(bm(A), bm(B)) for A, B in json.loads(open(path).readlines()[ln])["items"]]
res = None
for t in range(tries):
    rng = random.Random(5000 + 17 * t + ln)
    res, steps = repair.chain(items, rng, secs)
    if res in ("O1", "Qsharp"):
        break
open(out, "a").write(json.dumps({"file": path.split("/")[-1], "line": ln, "result": res, "steps": steps, "tries": t + 1}) + "\n")
