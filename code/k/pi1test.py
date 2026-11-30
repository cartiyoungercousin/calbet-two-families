"""D' when |Pi_P| = 1: for each family, P, p in Pi_P: F' = F - (Pi_P - p); test det M_0(x) for x in P.
modes: generic (3 draws GF(2^16)) and gf2 (beta=1, a'=1_Z)"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd
from itools import M0, partner, pair
from gf2m0 import good_Z
fn, lim = sys.argv[1], int(sys.argv[2]); rng = random.Random(3)
st = dict(cases=0, gen_fail=0, gf2_fail=0)
ex = []
for ln, line in enumerate(open(fn)):
    if ln >= lim: break
    d = json.loads(line); fam = Fam(d["family"])
    for x in fam.X:
        xp = partner(fam, x); P = pair(x, xp)
        Pi = [i for i in range(fam.m) if fam.T[i] == P]
        for p in Pi:
            sub = Fam([fam.items[i] for i in range(fam.m) if fam.T[i] != P or i == p])
            K = [w for w in sub.X if w not in P]
            ok = False
            for _ in range(3):
                ap = {w: rnd(rng) for w in K}; beta = {pair(w, partner(sub, w)): rnd(rng) for w in K}
                if det(M0(sub, x, ap, beta)[0]): ok = True; break
            st["cases"] += 1
            if not ok:
                st["gen_fail"] += 1; ex.append((d.get("name"), x, p))
            if good_Z(sub, x) is None: st["gf2_fail"] += 1
print(fn, json.dumps(st), ex[:5])
