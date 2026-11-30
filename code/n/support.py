"""How small can the support of l be?  For each family and k, try random k-subsets K of X
(several), l generic on K and 0 elsewhere; report the least k with det H(l) != 0."""
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "referee4"))
from r4lib import Fam, rnd
from hyperplane import pm_structure, arcs
from hyperB import detHl
fn = sys.argv[1]; lim = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
rng = random.Random(3)
for ln, line in enumerate(open(fn)):
    if ln >= lim: break
    rec = json.loads(line); fam = Fam(rec["family"], rec.get("name", str(ln)))
    st = pm_structure(fam)
    if st is None: continue
    lab = arcs(fam); X = fam.X
    best = None
    for k in range(1, len(X) + 1):
        hit = 0
        for _ in range(12):
            K = set(rng.sample(X, k))
            l = {x: (rnd(rng) if x in K else 0) for x in X}
            if detHl(fam, lab, l):
                hit += 1
        if hit and best is None:
            best = (k, hit)
            break
    print(fam.name, (fam.a, fam.b), "m", fam.m, "N", len(X), "least support k (hits/12):", best, flush=True)
