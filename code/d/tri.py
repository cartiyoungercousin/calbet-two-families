"""Triangular symplectic criterion (external Proposition 4): independent solver + end-to-end check.

Given an order < on I, W = F^d (d even) with the standard symplectic form omega, and phibar: X -> W:
 (a) omega(phibar p, phibar q) != 0 on every T-pair;  (b) phibar(Y_i) spans W for every i;
 (c) for every arc (i,j) (|A_i & B_j| <= 2) with j < i and every Q with A_i&B_j <= Q <= A_i, |Q| = 2:
     omega(phibar Q) = 0.
Then phi = (phibar, rho) with rho generic and F = pullback of omega give M_ij = 0 for j < i and a
nonzero diagonal, so |I| <= f.

Solver: for an order, collect the zero-pairs Z from (c); ghost points (phibar = 0, non-U points
only) satisfy every condition they appear in; live points are placed one by one, generically, in
the omega-orthogonal complement of their already placed Z-neighbours.  End-to-end check: build M
with the referee's meet-matrix code (rmat.Ctx) over GF(2^16) and verify M_ij = 0 for all j < i and
det M != 0."""
import time
from itertools import combinations, permutations
from common import *
import rmat


def omega(u, v):
    s = 0
    for k in range(0, len(u), 2):
        s ^= mul(u[k], v[k + 1]) ^ mul(u[k + 1], v[k])
    return s


def nullspace(rows, d):
    """basis of {v in F^d : r.v = 0 for all r in rows}."""
    M = [list(r) for r in rows]
    piv = []; r = 0
    for c in range(d):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        iv = rgf.inv(M[r][c]); M[r] = [mul(iv, x) for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [x ^ mul(f, y) for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M):
            break
    free = [c for c in range(d) if c not in piv]
    basis = []
    for fc in free:
        v = [0] * d; v[fc] = 1
        for i, pcol in enumerate(piv):
            v[pcol] = M[i][fc]          # char 2: minus = plus
        basis.append(v)
    return basis


def Jvec(u):
    """covector w -> omega(u, w)."""
    c = [0] * len(u)
    for k in range(0, len(u), 2):
        c[k + 1] = u[k]; c[k] = u[k + 1]
    return c


def arcs_of(items):
    m = len(items)
    return [(i, j) for i in range(m) for j in range(m) if i != j and pc(items[i][0] & items[j][1]) <= 2]


def zero_pairs(items, order):
    pos = {i: t for t, i in enumerate(order)}
    Z = set(); singles = set()
    for i, j in arcs_of(items):
        if pos[j] > pos[i]:
            continue
        A = items[i][0]; W = A & items[j][1]
        for Q in combinations(elems(A), 2):
            qm = bits(Q)
            if W & ~qm == 0:
                Z.add(qm)
        if pc(W) == 1:
            singles.add(elems(W)[0])
    return Z, singles


def place(items, U, Z, ghosts, d, rng, porder):
    phib = {}
    nbrs = {}
    for Q in Z:
        p, q = elems(Q); nbrs.setdefault(p, []).append(q); nbrs.setdefault(q, []).append(p)
    for p in porder:
        if p in ghosts:
            phib[p] = [0] * d; continue
        cons = [Jvec(phib[q]) for q in nbrs.get(p, []) if q in phib and any(phib[q])]
        basis = nullspace(cons, d) if cons else [[1 if r == c else 0 for r in range(d)] for c in range(d)]
        if not basis:
            if (U >> p) & 1:
                return None
            phib[p] = [0] * d; continue
        v = [0] * d
        for bv in basis:
            c = rgf.rnd(rng)
            v = [x ^ mul(c, y) for x, y in zip(v, bv)]
        phib[p] = v
    for A, B in items:
        p, q = elems(A & B)
        if not omega(phib[p], phib[q]):
            return None
    for A, B in items:
        if rgf.rank([phib[y] for y in elems(A | B)]) < d:
            return None
    return phib


def end_to_end(items, a, b, order, phib, d, rng):
    n = a + b - 2; fam = Fam(items)
    N = max(elems(fam.X())) + 1
    phi = {x: (phib.get(x, [0] * d)) + [rgf.rnd(rng) for _ in range(n - d)] for x in range(N)}
    F = {(2 * k, 2 * k + 1): 1 for k in range(d // 2)}
    M = rmat.Ctx(fam, a, b, phi).M(F)
    pos = {i: t for t, i in enumerate(order)}
    m = len(items)
    tri = all(M[i][j] == 0 for i in range(m) for j in range(m) if pos[j] < pos[i])
    diagonal = all(M[i][j] == 0 for i in range(m) for j in range(m) if i != j)
    return tri, rgf.det(M) != 0, diagonal


def heuristic_order(items, U, rng, noise):
    """min-feedback-style greedy: repeatedly choose the item to put LAST (every arc out of it to a
    remaining item becomes backward); cost 3 for an arc whose intersection lies in U, else 1."""
    m = len(items); left = set(range(m)); rev = []
    cost = {}
    for i, j in arcs_of(items):
        W = items[i][0] & items[j][1]
        cost[(i, j)] = 3 if (W & ~U) == 0 else 1
    while left:
        best = min(left, key=lambda i: sum(cost.get((i, j), 0) for j in left if j != i) + noise * rng.random())
        rev.append(best); left.remove(best)
    return rev[::-1]


def solve(items, a, b, rng, budget_s=20.0, exhaustive=False, place_tries=2):
    """exhaustive=True: all orders x all ghost subsets x all even d (place_tries random placements)."""
    n = a + b - 2; fam = Fam(items); X = fam.X(); U = fam.U()
    Xl = elems(X); nonU = [x for x in Xl if not (U >> x) & 1]
    ds = list(range(2, n + 1, 2))
    Ts = fam.Tset()
    t0 = time.time(); tries = 0; m = len(items)
    if exhaustive:
        orders = permutations(range(m))
    else:
        def gen():
            k = 0
            while True:
                k += 1
                yield heuristic_order(items, U, rng, noise=0 if k == 1 else rng.choice([0.5, 2, 5, 20]))
                o = list(range(m)); rng.shuffle(o); yield o
        orders = gen()
    seen = set(); timed_out = False
    for order in orders:
        if not exhaustive and time.time() - t0 > budget_s:
            timed_out = True; break
        order = list(order)
        if tuple(order) in seen:
            continue
        seen.add(tuple(order))
        Z, singles = zero_pairs(items, order)
        if any(Q in Z for Q in Ts):
            continue
        forced = set(y for y in singles if not (U >> y) & 1)
        if exhaustive:
            ghost_opts = [set(g) for k in range(len(nonU) + 1) for g in combinations(nonU, k)]
        else:
            ghost_opts = [forced, set(), forced | set(y for y in nonU if rng.random() < 0.3)]
        for ghosts in ghost_opts:
            for d in sorted(ds, reverse=True):
                for _ in range(place_tries):
                    tries += 1
                    porder = list(Xl); rng.shuffle(porder)
                    if rng.random() < 0.5:
                        porder.sort(key=lambda p: 0 if (U >> p) & 1 else 1)
                    phib = place(items, U, Z, ghosts, d, rng, porder)
                    if phib is None:
                        continue
                    tri, nz, diag = end_to_end(items, a, b, order, phib, d, rng)
                    pos = {i: t for t, i in enumerate(order)}
                    back = sum(1 for i, j in arcs_of(items) if pos[j] < pos[i])
                    return dict(ok=bool(tri and nz), end_to_end_tri=tri, end_to_end_det=nz, diagonal=diag,
                                d=d, ghosts=sorted(ghosts), order=order, backward_arcs=back,
                                tries=tries, sec=round(time.time() - t0, 2))
    return dict(ok=False, tries=tries, sec=round(time.time() - t0, 2), orders=len(seen),
                exhausted=exhaustive or not timed_out)
