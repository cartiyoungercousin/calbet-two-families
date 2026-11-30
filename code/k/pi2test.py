"""|Pi_P| = k sub-families (keep k of the Pi_P items, all others): does some orientation of P satisfy D'?
Generic test (referee-4 M0, 3 GF(2^16) draws).  usage: pi2test.py file limit k samples_per_P"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd
from itools import M0, partner, pair
from itertools import combinations
fn, lim, k, S = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = random.Random(9)
def dp(sub, x):
    K = [w for w in sub.X if w not in (x, partner(sub, x))]
    return any(det(M0(sub, x, {w: rnd(rng) for w in K}, {pair(w, partner(sub, w)): rnd(rng) for w in K})[0]) for _ in range(3))
st = dict(cases=0, one=0, both=0); ex = []
for ln, line in enumerate(open(fn)):
    if ln >= lim: break
    d = json.loads(line); fam = Fam(d["family"]); seen = set()
    for x in fam.X:
        xp = partner(fam, x); P = pair(x, xp)
        if P in seen: continue
        seen.add(P)
        Pi = [i for i in range(fam.m) if fam.T[i] == P]
        if len(Pi) < k: continue
        combs = list(combinations(Pi, k)); rng.shuffle(combs)
        for keep in combs[:S]:
            sub = Fam([fam.items[i] for i in range(fam.m) if fam.T[i] != P or i in keep])
            g1, g2 = dp(sub, x), dp(sub, xp)
            st["cases"] += 1; st["one"] += (g1 != g2); st["both"] += (not g1 and not g2)
            if not g1 and not g2: ex.append(d["name"])
print(fn, "k", k, json.dumps(st), ex[:5])
