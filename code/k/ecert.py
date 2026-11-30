"""2-factor certificate coverage: does some perfect matching E of X, disjoint from the PM 𝒯, make the
E-labelled arcs acyclic?  (h = generic multiple of each alternating cycle of 𝒯 ∪ E; H(h) triangular.)
usage: ecert.py file limit"""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, acyclic
from gf2m0 import partner_map

def pms(pts, pm):
    if not pts:
        yield []; return
    u = pts[0]
    for k in range(1, len(pts)):
        w = pts[k]
        if w == pm[u]: continue
        for rest in pms(pts[1:k] + pts[k+1:], pm):
            yield [frozenset((u, w))] + rest

def ecount(fam):
    pm = partner_map(fam); lab = {}
    for i in range(fam.m):
        for j in range(fam.m):
            if i != j:
                W = fam.W(i, j)
                if len(W) == 2: lab.setdefault(W, []).append((i, j))
    good = 0; tot = 0
    for E in pms(list(fam.X), pm):
        arcs = {i: [] for i in range(fam.m)}
        for e in E:
            for i, j in lab.get(e, ()): arcs[i].append(j)
        tot += 1; good += acyclic(list(range(fam.m)), arcs)
    return good, tot

if __name__ == "__main__":
    fn, lim = sys.argv[1], int(sys.argv[2]); n = 0; cov = 0; rates = []
    for ln, line in enumerate(open(fn)):
        if ln >= lim: break
        g, t = ecount(Fam(json.loads(line)["family"])); n += 1; cov += g > 0; rates.append(g / t)
    print(fn, "families", n, "E-certified", cov, "mean fraction of good E", round(sum(rates) / n, 4))
