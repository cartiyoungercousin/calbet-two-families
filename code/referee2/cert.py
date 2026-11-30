"""Independent Proposition 4 / Proposition E certificate search and end-to-end verification."""
import itertools, random
import numpy as np
import gf, rlib


def zero_pairs(F, pos, Z=None, sides=None):
    """Pairs Q forced to omega=0 by (c)/(E3) for backward arcs (j before i).
    Z: list of test sets (default B). sides: dict (i,j)->'A'|'B' (B-side variant: R with W<=R<=Z_j)."""
    Z = Z if Z is not None else F.B
    req = set()
    for i in range(F.m):
        for j in range(F.m):
            if i == j or pos[j] >= pos[i]:
                continue
            W = F.A[i] & Z[j]
            if len(W) >= 3:
                continue
            side = sides.get((i, j), 'A') if sides else 'A'
            host = F.A[i] if side == 'A' else Z[j]
            for Qp in itertools.combinations(sorted(host), 2):
                if W <= set(Qp):
                    req.add(frozenset(Qp))
    return req


def omega(u, v, d):
    """standard J form on F^d, char 2: sum u_{2k}v_{2k+1} + u_{2k+1}v_{2k}."""
    s = 0
    for k in range(0, d, 2):
        s ^= gf.mul(int(u[k]), int(v[k + 1])) ^ gf.mul(int(u[k + 1]), int(v[k]))
    return s


def Jv(v, d):
    w = np.zeros(d, dtype=np.int64)
    for k in range(0, d, 2):
        w[k] = v[k + 1]
        w[k + 1] = v[k]
    return w


def place(points, req, d, ghosts, rng, first=()):
    order = list(first) + [x for x in points if x not in first]
    rest = order[len(first):]
    rng.shuffle(rest)
    order = list(first) + rest
    phib = {}
    for x in order:
        if x in ghosts or d == 0:
            phib[x] = np.zeros(d, dtype=np.int64)
            continue
        cons = [Jv(phib[z], d) for z in phib if frozenset((x, z)) in req and phib[z].any()]
        if cons:
            N = gf.nullspace(np.array(cons, dtype=np.int64))
            if N.shape[0] == 0:
                phib[x] = np.zeros(d, dtype=np.int64)
                continue
            coef = gf.rndvec(N.shape[0], rng)
            v = np.zeros(d, dtype=np.int64)
            for t in range(N.shape[0]):
                v ^= gf.vmul(N[t], int(coef[t]))
            phib[x] = v
        else:
            phib[x] = gf.rndvec(d, rng)
    return phib


def check_abc(F, phib, d, req, Z=None):
    Z = Z if Z is not None else F.B
    for T in F.Tset:
        p, q = sorted(T)
        if omega(phib[p], phib[q], d) == 0:
            return False, 'a'
    for Qp in req:
        p, q = sorted(Qp)
        if p in phib and q in phib and omega(phib[p], phib[q], d) != 0:
            return False, 'c'
    for i in range(F.m):
        if gf.rank(np.array([phib[x] for x in sorted(F.Y[i])], dtype=np.int64)) != d:
            return False, 'b'
    return True, ''


def end_to_end(F, phib, d, pos, rng):
    """phi = (phib, rho) with rho random in F^{n-d}; F = J_d + 0. Returns (triangular, diag_nonzero, M)."""
    n = F.n
    phi = {x: np.concatenate([phib[x], gf.rndvec(n - d, rng)]) for x in F.X}
    Fm = np.zeros((n, n), dtype=np.int64)
    for k in range(0, d, 2):
        Fm[k, k + 1] = Fm[k + 1, k] = 1
    M = rlib.meet_matrix(F, phi, Fm)
    tri = all(M[i, j] == 0 for i in range(F.m) for j in range(F.m) if pos[j] < pos[i])
    dg = all(M[i, i] != 0 for i in range(F.m))
    return tri, dg, M


def greedy_order(F, rng, noise=0.5):
    arcset = {}
    for (i, j) in rlib.arcs(F):
        W = F.A[i] & F.B[j]
        arcset[(i, j)] = 3.0 if len(W) == 1 else 1.0
    remaining = set(range(F.m))
    order = []
    while remaining:
        best = None
        for j in remaining:
            cost = sum(arcset.get((i, j), 0) for i in remaining if i != j) + noise * rng.random()
            if best is None or cost < best[0]:
                best = (cost, j)
        order.append(best[1])
        remaining.remove(best[1])
    return order


def solve_prop4(F, rng, tries=40, Z=None, sides=None):
    """Search for Proposition 4 data. Returns dict or None."""
    n = F.n
    for t in range(tries):
        order = greedy_order(F, rng, noise=0.3 + t) if t % 3 != 2 else rng.sample(range(F.m), F.m)
        pos = {it: k for k, it in enumerate(order)}
        req = zero_pairs(F, pos, Z, sides)
        if req & F.Tset:
            continue
        # forced ghosts: points y such that some required pair-set covers all pairs {y,z}, z in A_i
        forced = set()
        for i in range(F.m):
            for j in range(F.m):
                if i != j and pos[j] < pos[i]:
                    W = F.A[i] & (Z[j] if Z else F.B[j])
                    if len(W) == 1:
                        forced |= W
        if forced & F.U:
            continue
        maxd = n if n % 2 == 0 else n - 1
        for d in range(maxd, 1, -2):
            for ghosts in (forced, set(), forced | {x for x in F.X if x not in F.U and rng.random() < 0.3}):
                phib = place(F.X, req, d, ghosts, rng, first=sorted(F.U))
                ok, why = check_abc(F, phib, d, req)
                if ok:
                    return dict(order=order, pos=pos, d=d, phib=phib, req=req, ghosts=sorted(ghosts))
    return None
