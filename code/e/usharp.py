"""Theorem U#  (agent E).  G = weighted Tutte matrix of the T-graph (random nonzero weights over
GF(2^16)), r = rank G.  Condition, for every i:
   rank G[Y_i & U, U] = r     or     rank G[Y_i & U, U] = rank G[B_i & U, U] + (a-2).
If r <= n and the condition holds, |I| <= f (proof in CALBET_E.md, Section 2).
Also reports Theorem U (U <= Y_i for all i) for comparison.  Usage: py usharp.py SET [SET ...]"""
import sys, json, random
from ecommon import *
import rgf


def test(items, a, b, rng, tries=3):
    n = a + b - 2; F, X, U, Ts = info(items); Ul = elems(U)
    thmU = all(U & ~(A | B) == 0 for A, B in items)
    best = None
    for _ in range(tries):
        lam = {t: (rgf.rnd(rng) or 1) for t in Ts}
        G = {u: {v: 0 for v in Ul} for u in Ul}
        for t in Ts:
            p, q = elems(t); G[p][q] = G[q][p] = lam[t]
        rk = lambda Z: rgf.rank([[G[u][v] for v in Ul] for u in elems(Z & U)]) if Z & U else 0
        r = rk(U)
        if r > n:
            best = dict(ok=False, why="rank>n", r=r); continue
        bad = []
        for i, (A, B) in enumerate(items):
            rY = rk(A | B)
            if rY == r: continue
            if rY == rk(B) + a - 2: continue
            bad.append(i)
        res = dict(ok=not bad, r=r, nbad=len(bad), thmU=thmU)
        if not bad: return res
        best = res
    return best


if __name__ == "__main__":
    rng = random.Random(7); out = {}
    for s in sys.argv[1:]:
        fams = load(s); tot = ok = tu = 0
        for name, a, b, items in fams:
            F, X, U, Ts = info(items)
            if pc(X) == a + b - 2: continue
            r = test(items, a, b, rng); tot += 1; ok += r["ok"]; tu += r.get("thmU", False)
        out[s] = dict(nonrestricted=tot, Usharp=ok, ThmU=tu)
        print(s, out[s], flush=True)
