"""|Pi_P| = 1 sub-families: does at least one orientation of P satisfy D'?  Also over random strong-valid
families from genbig/stored.  usage: pi1both.py file limit"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd
from itools import M0, partner, pair
fn, lim = sys.argv[1], int(sys.argv[2]); rng = random.Random(3)
def dp(sub, x):
    K = [w for w in sub.X if w not in (x, partner(sub, x))]
    for _ in range(3):
        ap = {w: rnd(rng) for w in K}; beta = {pair(w, partner(sub, w)): rnd(rng) for w in K}
        if det(M0(sub, x, ap, beta)[0]): return True
    return False
st = dict(cases=0, one_fail=0, both_fail=0)
for ln, line in enumerate(open(fn)):
    if ln >= lim: break
    d = json.loads(line); fam = Fam(d["family"]); seen = set()
    for x in fam.X:
        xp = partner(fam, x); P = pair(x, xp)
        if P in seen: continue
        seen.add(P)
        for p in [i for i in range(fam.m) if fam.T[i] == P]:
            sub = Fam([fam.items[i] for i in range(fam.m) if fam.T[i] != P or i == p])
            g1, g2 = dp(sub, x), dp(sub, xp)
            st["cases"] += 1; st["one_fail"] += (g1 != g2); st["both_fail"] += (not g1 and not g2)
print(fn, json.dumps(st))
