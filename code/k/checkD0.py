"""Independent check (referee-4 D0_digraph/acyclic) that a family resists Theorem D for every (x,w0),
plus its D' status.  usage: checkD0.py fam.json"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, valid, acyclic, det, rnd
from itools import partner, classes, M0, pair
# D0_digraph copied verbatim from referee4/t9_Dprime.py
def D0_digraph(fam, x, w0, cl):
    xp = partner(fam, x)
    hard = [i for i in range(fam.m) if cl[i] != "o"]
    arcs = {i: [] for i in hard}
    for i in hard:
        for j in hard:
            if i == j:
                continue
            W = fam.W(i, j)
            if len(W) != 2:
                continue
            if xp in W and (cl[i], cl[j]) in (("Pi", "al"), ("be", "Pi")):
                arcs[i].append(j)
            if W == pair(x, w0) and (cl[i], cl[j]) in (("al", "be"), ("al", "Pi"), ("Pi", "be")):
                arcs[i].append(j)
    return hard, arcs


fam = Fam(json.load(open(sys.argv[1]))); assert valid(fam)
rng = random.Random(1)
acyc = []
for x in fam.X:
    xp = partner(fam, x); cl = classes(fam, x)
    for w0 in fam.X:
        if w0 in (x, xp): continue
        hard, arcs = D0_digraph(fam, x, w0, cl)
        if acyclic(hard, arcs): acyc.append((x, w0))
dp = []
for x in fam.X:
    K = [w for w in fam.X if w not in (x, partner(fam, x))]
    ok = any(det(M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, partner(fam, w)): rnd(rng) for w in K})[0]) for _ in range(3))
    dp.append(ok)
print("m", fam.m, "D0-acyclic pairs", acyc, "D' ok per x", dp)
