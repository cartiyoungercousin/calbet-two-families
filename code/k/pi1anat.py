"""Anatomy of |Pi_P| = 1 failures: excursion label counts (beta=1) under x and x'."""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam
from collections import Counter
from gf2m0 import partner_map, good_Z

def exc_counts(sub, x, p):
    pm = partner_map(sub); xp = pm[x]
    cl = {}
    for i in range(sub.m):
        if i == p: cl[i] = "Pi"
        elif x in sub.S[i] and xp in sub.C[i]: cl[i] = "al"
        elif x in sub.C[i] and xp in sub.S[i]: cl[i] = "be"
    def lab(i, j):
        W = sub.W(i, j)
        return W if len(W) == 2 else None
    cnt = Counter(); kinds = Counter()
    for j in cl:
        if cl[j] == "al":
            W1, W2 = lab(p, j), lab(j, p)
            if W1 and W2: (v,) = W2 - {x}; cnt[v] += 1; kinds["al"] += 1
        if cl[j] == "be":
            W1, W2 = lab(p, j), lab(j, p)
            if W1 and W2: (u,) = W1 - {x}; cnt[u] += 1; kinds["be"] += 1
    for j in cl:
        if cl[j] != "al" or not lab(p, j): continue
        for l in cl:
            if cl[l] != "be": continue
            W = lab(j, l)
            if W and lab(l, p):
                (w,) = W - {x}; cnt[w] += 1; kinds["ab"] += 1
    return cnt, kinds

for line in open("../i/data/sat.jsonl"):
    d = json.loads(line)
    if d["name"] not in ("pm_4_5.jsonl#3531", "pm_4_5.jsonl#4376"): continue
    fam = Fam(d["family"]); pm = partner_map(fam)
    for x in fam.X:
        P = frozenset((x, pm[x]))
        for p in [i for i in range(fam.m) if fam.T[i] == P]:
            keep = [i for i in range(fam.m) if fam.T[i] != P or i == p]
            sub = Fam([fam.items[i] for i in keep]); pp = keep.index(p)
            if good_Z(sub, x) is None:
                K = [w for w in sub.X if w not in P]
                for xx in (x, pm[x]):
                    c, k = exc_counts(sub, xx, pp)
                    print(d["name"], "x", xx, "rp", sorted(sub.R[pp]), "S_p", sorted(sub.S[pp]), "C_p", sorted(sub.C[pp]),
                          "counts", {w: c[w] for w in K}, dict(k), "ok" if good_Z(sub, xx) else "FAIL")
