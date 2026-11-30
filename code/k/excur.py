"""Pi-excursion digraph of M_0(x): Pi_i -> Pi_k if an excursion (via al, be, or al->be) exists.
Report SCC sizes.  usage: excur.py file limit"""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, sccs
from collections import Counter
from gf2m0 import partner_map

def excursion_graph(fam, x):
    pm = partner_map(fam); xp = pm[x]; P = frozenset((x, xp))
    cl = {}
    for i in range(fam.m):
        if fam.T[i] == P: cl[i] = "Pi"
        elif x in fam.S[i] and xp in fam.C[i]: cl[i] = "al"
        elif x in fam.C[i] and xp in fam.S[i]: cl[i] = "be"
    hard = list(cl)
    arc = {i: set() for i in hard}
    for i in hard:
        for j in hard:
            if i == j or len(fam.W(i, j)) != 2: continue
            pat = (cl[i], cl[j])
            if pat in (("Pi", "al"), ("Pi", "be"), ("al", "Pi"), ("be", "Pi"), ("al", "be")):
                arc[i].add(j)
    Pi = [i for i in hard if cl[i] == "Pi"]
    ex = {i: set() for i in Pi}
    for i in Pi:
        for j in arc[i]:
            for k in arc[j]:
                if cl[k] == "Pi": ex[i].add(k)
                elif cl[j] == "al" and cl[k] == "be":
                    for l in arc[k]:
                        if cl[l] == "Pi": ex[i].add(l)
    return Pi, ex

if __name__ == "__main__":
    fn, lim = sys.argv[1], int(sys.argv[2])
    c = Counter(); acyc = 0; tot = 0; famacyc = 0
    for ln, line in enumerate(open(fn)):
        if ln >= lim: break
        fam = Fam(json.loads(line)["family"]); some = False
        for x in fam.X:
            Pi, ex = excursion_graph(fam, x)
            arcs = {i: [k for k in ex[i] if k != i] for i in Pi}
            comps = sccs(Pi, arcs)
            mx = max(len(cc) for cc in comps)
            c[mx] += 1; tot += 1
            if mx == 1: acyc += 1; some = True
        famacyc += some
    print(fn, "orient", tot, "acyclic", acyc, "fam_with_acyclic_x", famacyc, "maxSCC dist", sorted(c.items()))
