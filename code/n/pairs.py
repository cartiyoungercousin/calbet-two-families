"""Two-point pencils: for every pair {x,y} of points, is det(s E_x + t E_y) not identically zero?
(E_x: diag [x notin T_i], off-diag [x in A_i & B_j] on 2-arcs.)  4 random (s,t) per pair over
GF(2^16).  Also: GF(2) rank of each E_x, and whether working pairs are T-pairs."""
import sys, os, json, random
from itertools import combinations
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "referee4"))
sys.path.insert(0, os.path.join(HERE, "..", "k"))
from r4lib import Fam, rnd
from hyperplane import pm_structure, arcs
from hyperB import detHl
fn = sys.argv[1]; lim = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
rng = random.Random(9)
nofam = 0; tot = 0
for ln, line in enumerate(open(fn)):
    if ln >= lim: break
    rec = json.loads(line); fam = Fam(rec["family"], rec.get("name", str(ln)))
    st = pm_structure(fam)
    if st is None: continue
    tot += 1
    pairs_T, part = st
    lab = arcs(fam); X = fam.X
    good = []; goodT = 0
    for x, y in combinations(X, 2):
        ok = False
        for _ in range(4):
            l = {z: 0 for z in X}; l[x] = rnd(rng); l[y] = rnd(rng)
            if detHl(fam, lab, l): ok = True; break
        if ok:
            good.append((x, y)); goodT += part[x] == part[y]
    if not good: nofam += 1
    print(fam.name, (fam.a, fam.b), "m", fam.m, "working pairs", len(good), "of", len(X)*(len(X)-1)//2,
          "(T-pairs among them:", goodT, ")", flush=True)
print("SUMMARY", os.path.basename(fn), "pm families", tot, "with no working pair", nofam)
