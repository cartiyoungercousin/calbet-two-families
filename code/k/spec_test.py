"""Which specialisations of M_0(x) keep det != 0?  modes: generic, beta1 (all beta_Q = 1), 
usage: spec_test.py file.jsonl limit"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd, valid
from itools import M0, partner, pair
fn, lim = sys.argv[1], int(sys.argv[2])
rng = random.Random(5)
cnt = {}
def ok(fam, x, mode, draws=3):
    xp = partner(fam, x); K = [w for w in fam.X if w not in (x, xp)]
    for _ in range(draws):
        ap = {w: rnd(rng) for w in K}
        if mode == "beta1":
            beta = {pair(w, partner(fam, w)): 1 for w in K}
        else:
            beta = {pair(w, partner(fam, w)): rnd(rng) for w in K}
        M, hard, cl = M0(fam, x, ap, beta)
        if det(M):
            return True
    return False
famstat = {"generic_all": 0, "beta1_all": 0, "beta1_some": 0, "n": 0}
for ln, line in enumerate(open(fn)):
    if ln >= lim: break
    d = json.loads(line); fam = Fam(d["family"])
    g = [ok(fam, x, "generic") for x in fam.X]
    b1 = [ok(fam, x, "beta1") for x in fam.X]
    famstat["n"] += 1; famstat["generic_all"] += all(g); famstat["beta1_all"] += all(b1); famstat["beta1_some"] += any(b1)
print(fn, json.dumps(famstat))
