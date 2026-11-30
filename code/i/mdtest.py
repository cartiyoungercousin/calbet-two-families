"""Run agent H's MD_k SAT (h/md.py) on saturated PM families (sample)."""
import sys, os, json, time, random
from icommon import *
sys.path.insert(0, os.path.join(HERE, "..", "h"))
import md
fams = load_sat(); random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 0).shuffle(fams)
k = int(sys.argv[2])
out = open(os.path.join(HERE, "logs", f"md{k}_sample.jsonl"), "a")
for name, items, a, b in fams[:int(sys.argv[1])]:
    t0 = time.time()
    r = md.solve(items, k)
    ok = r is not None and r is not False
    rec = dict(name=name, a=a, b=b, m=len(items), k=k, found=bool(ok), secs=round(time.time() - t0, 2))
    print(rec, flush=True); out.write(json.dumps(rec) + "\n")
