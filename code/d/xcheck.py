"""Cross-check common.NK against the referee's rmat.KCtx class-coefficient form (same psi)."""
import random, json
from itertools import combinations
from common import *
import rmat
fams = [f for f in load_all() if pc(Fam(f[3]).X()) > f[1] + f[2] - 2]
rng0 = random.Random(5)
bad = tot = 0
for name, a, b, items in rng0.sample(fams, 40):
    n = a + b - 2
    fam = Fam(items); X = fam.X(); N = max(elems(X)) + 1
    for Kt in rng0.sample(list(combinations(elems(X), n)), 3):
        K = bits(Kt)
        kc = rmat.KCtx(fam, a, b, K, random.Random(1), N)
        me = NK(items, K, random.Random(2))
        # copy referee psi into mine (referee coordinates = position in sorted K)
        for y in me.O:
            me.psi[y] = {p: kc.ctx.phi[y][kc.idx[p]] for p in me.Kl}
        lamr = {ci: me.lam[t] for ci, t in enumerate(kc.TK)}
        for i in range(fam.m):
            for j in range(fam.m):
                tot += 1
                if rmat.lin(kc.class_coeffs(i, j), lamr) != me.entry(i, j):
                    bad += 1
print("entries", tot, "mismatches", bad)
