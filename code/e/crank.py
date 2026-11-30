"""Numerical rank of the c-vectors c_i = iota_F phi(A_i) in Lambda^{a-2} F^n over GF(2^16),
generic, or at the ghost point phi(x) in rad F."""
import random
from itertools import combinations
from ecommon import *
import rgf
mul = rgf.mul


def cvecs(items, a, b, rng, ghost=None):
    n = a + b - 2; F, X, U, Ts = info(items)
    phi = {y: [rgf.rnd(rng) for _ in range(n)] for y in elems(X)}
    Fm = [[0] * n for _ in range(n)]
    for p in range(n):
        for q in range(p + 1, n):
            Fm[p][q] = Fm[q][p] = rgf.rnd(rng)
    if ghost is not None:
        phi[ghost] = [0] * (n - 1) + [1]
        for p in range(n): Fm[p][n - 1] = Fm[n - 1][p] = 0
    def Fv(u, v):
        s = 0
        for p in range(n):
            if u[p]:
                for q in range(n):
                    if v[q] and Fm[p][q]: s ^= mul(mul(u[p], Fm[p][q]), v[q])
        return s
    idx = {R: t for t, R in enumerate(combinations(range(n), a - 2))}
    rows = []
    for A, B in items:
        Al = elems(A); vec = [0] * len(idx)
        for Q in combinations(Al, 2):
            fv = Fv(phi[Q[0]], phi[Q[1]])
            if not fv: continue
            vs = [phi[y] for y in Al if y not in Q]
            for R, t in idx.items():   # Plucker coordinate of wedge(vs) at R
                d = rgf.det([[v[r] for r in R] for v in vs]) if vs else 1
                if d: vec[t] ^= mul(fv, d)
        rows.append(vec)
    return rows


def crank(items, a, b, rng, ghost=None):
    rows = cvecs(items, a, b, rng, ghost)
    return rgf.rank(rows)
