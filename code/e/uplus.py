"""Theorem U#+ (agent E): weighted Tutte matrix G of the T-graph (rank r <= n), non-U points ghosts,
FREE test sets.  For each j it suffices to find Bh_j (|Bh_j| = b, Bh_j & A_j = T_j, points of X or
dummies) with
 (i)  for every i != j there is no T-pair P with  A_i & Bh_j <= P <= A_i;
 (ii) rank G[Yh_j] = r  or  rank G[Yh_j] = rank G[Bh_j] + (a-2),  Yh_j = A_j u Bh_j  (rows in U).
Conditions are per j, so the criterion is local.  Usage: py uplus.py SET [SET..] [--order]"""
import sys, json, random
from itertools import combinations
from ecommon import *
import rgf


def tutte(items, rng):
    F, X, U, Ts = info(items); Ul = elems(U)
    G = {u: {v: 0 for v in Ul} for u in Ul}
    for t in Ts:
        p, q = elems(t); c = rgf.rnd(rng) or 1; G[p][q] = G[q][p] = c
    def rk(Z):
        rows = [[G[u][v] for v in Ul] for u in elems(Z & U)]
        return rgf.rank(rows) if rows else 0
    return rk, rk(U)


def good_test(items, a, b, j, rk, r, Tin):
    """search Bh_j; Tin[i] = list of T-pairs inside A_i.  Returns Bh_j (bitmask, dummies as count) or None."""
    n = a + b - 2; F, X, U, Ts = info(items)
    Aj, Bj = items[j]; Tj = Aj & Bj
    cand = elems(X & ~Aj)
    # prefer U-points first; allow up to b-2 dummies (k = number of real points)
    for k in range(min(len(cand), b - 2), -1, -1):
        for R in combinations(cand, k):
            Bh = Tj | bits(R)
            ok = True
            for i, (Ai, _) in enumerate(items):
                if i == j: continue
                W = Ai & Bh
                if pc(W) <= 2 and any(W & ~P == 0 for P in Tin[i]):
                    ok = False; break
            if not ok: continue
            rY = rk(Aj | Bh)
            if rY == r or rY == rk(Bh) + a - 2:
                return Bh, b - 2 - k
    return None


def test(items, a, b, rng):
    n = a + b - 2; F, X, U, Ts = info(items)
    rk, r = tutte(items, rng)
    if r > n: return dict(ok=False, why="r>n")
    Tin = [[P for P in Ts if P & ~A == 0] for A, B in items]
    bad = 0
    for j in range(len(items)):
        if good_test(items, a, b, j, rk, r, Tin) is None:
            bad += 1
    return dict(ok=bad == 0, bad=bad)


if __name__ == "__main__":
    rng = random.Random(3)
    for s in sys.argv[1:]:
        tot = ok = 0
        for name, a, b, items in load(s):
            F, X, U, Ts = info(items)
            if pc(X) == a + b - 2: continue
            if pc(X) > 13: continue
            tot += 1; ok += test(items, a, b, rng)["ok"]
        print(s, dict(nonrestricted=tot, Uplus=ok), flush=True)
