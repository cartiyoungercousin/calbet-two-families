"""Theorem O-Y0 coverage test (families with |U| <= n, K containing U).
Specialise psi(y) to have zero U-coordinates for y in Y0 (subset of O = X minus K).  Then every
entry whose cross intersection W meets Y0 vanishes, and the diagonal survives iff the bipartite
graph (Y_i & O) -> (K minus Y_i) (Y0-points only to non-U rows) has a perfect matching.
Certificate: remaining arcs acyclic and all diagonals survive.  Also reports, for families with no
certificate, the minimum number of cyclic vertices."""
import json, sys
from itertools import combinations
from common import *
from supU_survey import comps


def pm(left, right_of):
    match = {}
    def aug(u, seen):
        for v in right_of[u]:
            if v in seen: continue
            seen.add(v)
            if v not in match or aug(match[v], seen):
                match[v] = u; return True
        return False
    return all(aug(u, set()) for u in left)


def check(items, K, U, Y0):
    m = len(items)
    for A, B in items:
        Y = A | B
        left = elems(Y & ~K)
        rows = elems(K & ~Y)
        ro = {y: [r for r in rows if not ((Y0 >> y) & 1 and (U >> r) & 1)] for y in left}
        if not pm(left, ro):
            return None
    arcs = []
    for i in range(m):
        for j in range(m):
            if i == j: continue
            W = items[i][0] & items[j][1]
            if pc(W) <= 2 and (W & ~K) and not (W & Y0):
                arcs.append((i, j))
    return comps(m, arcs)


if __name__ == "__main__":
    res = []
    for name, a, b, items in load_all():
        n = a + b - 2; fam = Fam(items); X = fam.X(); U = fam.U()
        if pc(X) == n or pc(U) > n: continue
        best = None
        for add in combinations(elems(X & ~U), n - pc(U)):
            K = U | bits(add); O = elems(X & ~K)
            for r in range(len(O) + 1):
                for Y0 in combinations(O, r):
                    cs = check(items, K, U, bits(Y0))
                    if cs is None: continue
                    key = sum(len(c) for c in cs)
                    if best is None or key < best[0]:
                        best = (key, elems(X & ~K), list(Y0), [len(c) for c in cs])
        res.append(dict(name=name, m=len(items), O=pc(X) - n, U=pc(U), n=n, best=best))
    cov = sum(1 for r in res if r["best"] and r["best"][0] == 0)
    print("families", len(res), "certified by O-Y0:", cov)
    for r in res:
        if not (r["best"] and r["best"][0] == 0): print(r)
    json.dump(res, open("logs/thmOY0.json", "w"))
