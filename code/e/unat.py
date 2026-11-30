r"""Theorem U-natural (agent E), T-graph a matching with |U| = 2t <= n.  Diagonal certificate exists if
there is psi: X\U -> F^D, D = n - 2t, with psi(S_i\U) independent modulo span psi(C_i\U) for all i.
Searched here over coordinate colourings col: X\U -> {0,..,D} (psi(y) = e_col(y), e_0 = 0):
S_i\U rainbow with nonzero colours, disjoint from the nonzero colours used on C_i\U.  SAT (CaDiCaL).
Usage: py unat.py SET [SET ...]"""
import sys, json
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from ecommon import *


def is_matching(Ts):
    seen = 0
    for t in Ts:
        if seen & t: return False
        seen |= t
    return True


def solve(items, a, b):
    n = a + b - 2; F, X, U, Ts = info(items)
    if not is_matching(Ts): return None
    t = len(Ts); D = n - 2 * t
    if D < 0: return dict(ok=False, why="2t>n")
    N = elems(X & ~U); pool = IDPool(); cl = []
    v = lambda y, c: pool.id((y, c))
    for y in N:
        cl += CardEnc.equals([v(y, c) for c in range(D + 1)], 1, vpool=pool, encoding=EncType.seqcounter).clauses
    for A, B in items:
        S = elems((A & ~B) & ~U); C = elems((B & ~A) & ~U)
        for y in S:
            cl.append([-v(y, 0)])
        for c in range(1, D + 1):
            for k, y in enumerate(S):
                for y2 in S[k + 1:]:
                    cl.append([-v(y, c), -v(y2, c)])
                for z in C:
                    cl.append([-v(y, c), -v(z, c)])
    s = Cadical153(bootstrap_with=cl)
    ok = s.solve()
    col = None
    if ok:
        mdl = set(l for l in s.get_model() if l > 0)
        col = {y: next(c for c in range(D + 1) if v(y, c) in mdl) for y in N}
    return dict(ok=ok, D=D, t=t, col=col)


def verify(items, a, b, col):
    """independent: build phi (U -> hyperbolic basis + random radical part, non-U -> e_col),
    F = sum lam_k e_k^* ^ f_k^*, c_i, test spaces L_j >= phi(B_j), check P diagonal & nonsingular."""
    import random, rgf
    from propE import cverify
    rng = random.Random(5); n = a + b - 2
    F, X, U, Ts = info(items); Ts = sorted(Ts); t = len(Ts); D = n - 2 * t
    # phibar into W = F^(2t), standard symplectic: p_k -> e_{2k}, q_k -> e_{2k+1}; non-U -> 0 (ghost)
    phib = {}
    for k, T in enumerate(Ts):
        p, q = elems(T); phib[p] = [int(r == 2 * k) for r in range(2 * t)]; phib[q] = [int(r == 2 * k + 1) for r in range(2 * t)]
    for y in elems(X & ~U): phib[y] = [0] * (2 * t)
    rho = {x: [rgf.rnd(rng) for _ in range(D)] for x in elems(U)}
    for y, c in col.items(): rho[y] = [int(r == c - 1) for r in range(D)] if c else [0] * D
    # reuse cverify with phi = (phibar, rho): monkeypatch the random rho by passing an rng that is unused
    return cverify_fixed(items, a, b, phib, rho, 2 * t)


def cverify_fixed(items, a, b, phib, rho, d):
    import random, rgf
    from itertools import combinations
    mul = rgf.mul; rng = random.Random(11); n = a + b - 2
    phi = {x: list(phib[x]) + list(rho[x]) for x in phib}
    def Fv(u, v):
        s = 0
        for k in range(0, d, 2): s ^= mul(u[k], v[k + 1]) ^ mul(u[k + 1], v[k])
        return s
    from propE import rank
    L = []
    for A, B in items:
        basis = []
        for y in elems(B):
            if rank(basis + [phi[y]]) > len(basis): basis.append(phi[y])
        S = [phi[s] for s in elems(A & ~B)]
        if rank(basis + S) != len(basis) + len(S): return False
        while len(basis) < b:
            w = [rgf.rnd(rng) for _ in range(n)]
            if rank(basis + [w] + S) == len(basis) + 1 + len(S): basis.append(w)
        L.append(basis)
    m = len(items); P = [[0] * m for _ in range(m)]
    for i, (A, B) in enumerate(items):
        Al = elems(A); terms = []
        for Q in combinations(Al, 2):
            fv = Fv(phi[Q[0]], phi[Q[1]])
            if fv: terms.append((fv, [phi[x] for x in Al if x not in Q]))
        for j in range(m):
            s = 0
            for fv, vs in terms:
                dt = rgf.det([list(r) for r in zip(*(vs + L[j]))])
                if dt: s ^= mul(fv, dt)
            P[i][j] = s
    diag = all(P[i][j] == 0 for i in range(m) for j in range(m) if i != j)
    return diag and all(P[i][i] for i in range(m))


if __name__ == "__main__":
    import usharp, random
    for s in sys.argv[1:]:
        fams = load(s); tot = mt = ok = us = 0
        for name, a, b, items in fams:
            F, X, U, Ts = info(items)
            if pc(X) == a + b - 2: continue
            tot += 1
            r = solve(items, a, b)
            if r is None: continue
            mt += 1
            if r["ok"]:
                assert verify(items, a, b, r["col"]), name
                ok += 1
            us += usharp.test(items, a, b, random.Random(1))["ok"]
        print(s, dict(nonrestricted=tot, matching=mt, Unat_colouring=ok, Usharp=us), flush=True)
