"""Retry the tropical unique-leading-term test on listed families (file idx per line) with a mode."""
import sys, json, random
from collections import Counter
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from tropmeet import run
mode, trials, lst = sys.argv[1], int(sys.argv[2]), sys.argv[3]; rng = random.Random(9); tot = Counter()
paths = {}
import glob
for p in glob.glob("data/*.json") + glob.glob("b/data/*.json") + glob.glob("c/data/*.json"): paths[p.replace("\\", "/").split("/")[-1]] = p
for line in open(lst):
    fn, k = line.split(); k = int(k); d = json.load(open(paths[fn])); a, b = d["a"], d["b"]
    fam = (d["families"] if "families" in d else [dict(family=d["family"])])[k]["family"]
    res = Counter(run(fam, a, b, mode, rng)[0] for _ in range(trials))
    tot["ok" if res["UNIQUE"] else "none"] += 1
    print(json.dumps(dict(file=fn, idx=k, m=len(fam), **res)), flush=True)
print("TOTAL", mode, dict(tot))
