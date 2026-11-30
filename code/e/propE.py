"""Agent E: Proposition E (Proposition 4 with relaxed spanning condition (b#) and side choice).
Data: order <, phibar: X -> W = F^d (d even, standard symplectic omega), with
 (a)  omega(phibar T_i) != 0;
 (b#) for every i: phibar(Y_i) spans W, OR phibar(S_i) is independent modulo span phibar(B_i);
 (c)  every backward arc (i,j) (j < i): omega(phibar R) = 0 for all pairs W <= R <= A_i (A-side),
      or -- only if phibar(Y_j) spans W -- for all pairs W <= R <= B_j (B-side).
Certificate: c_i = iota_F phi(A_i) with phi = (phibar, rho), rho generic in F^(n-d); test b-spaces
L_j >= phi(B_j), L_j transverse to phi(S_j); P_ij = c_i ^ wedge(L_j) is triangular, nonzero diagonal.
cverify() recomputes P from scratch (independent of the constraint logic)."""
import random, time
from itertools import combinations
from ecommon import *
import rgf
import tri
mul = rgf.mul


def rank(vecs):
    vecs = [v for v in vecs if any(v)]
    return rgf.rank(vecs) if vecs else 0


def bsharp_ok(items, phib, d, a):
    """per item: 'span', 'indep' or None."""
    out = []
    for A, B in items:
        Y = [phib[y] for y in elems(A | B)]
        rY = rank(Y)
        if rY == d:
            out.append("span"); continue
        rB = rank([phib[y] for y in elems(B)])
        out.append("indep" if rY == rB + a - 2 else None)
    return out


def cverify(items, a, b, order, phib, d, rng):
    """Independent end-to-end check: P_ij = c_i ^ beta_j over GF(2^16)."""
    n = a + b - 2; F, X, U, Ts = info(items)
    phi = {x: list(phib.get(x, [0] * d)) + [rgf.rnd(rng) for _ in range(n - d)] for x in elems(X)}
    def Fv(u, v):
        s = 0
        for k in range(0, d, 2):
            s ^= mul(u[k], v[k + 1]) ^ mul(u[k + 1], v[k])
        return s
    L = []
    for A, B in items:
        basis = []
        for y in elems(B):
            if rank(basis + [phi[y]]) > len(basis): basis.append(phi[y])
        S = [phi[s] for s in elems(A & ~B)]
        while len(basis) < b:
            v = [rgf.rnd(rng) for _ in range(n)]
            if rank(basis + [v] + S) == len(basis) + 1 + len(S): basis.append(v)
            else:
                # fallback: generic attempts only
                if rng.random() < 0.01: return False, False
        L.append(basis)
    m = len(items); P = [[0] * m for _ in range(m)]
    for i, (A, B) in enumerate(items):
        Al = elems(A)
        terms = []
        for Q in combinations(Al, 2):
            fv = Fv(phi[Q[0]], phi[Q[1]])
            if fv: terms.append((fv, [phi[x] for x in Al if x not in Q]))
        for j in range(m):
            s = 0
            for fv, vs in terms:
                dt = rgf.det([list(r) for r in zip(*(vs + L[j]))])
                if dt: s ^= mul(fv, dt)
            P[i][j] = s
    pos = {i: t for t, i in enumerate(order)}
    trio = all(P[i][j] == 0 for i in range(m) for j in range(m) if pos[j] < pos[i])
    return trio, all(P[i][i] for i in range(m)) and rgf.det(P) != 0


def zero_pairs(items, order, side):
    pos = {i: t for t, i in enumerate(order)}
    Z = set(); singles = set()
    for i, j in tri.arcs_of(items):
        if pos[j] > pos[i]: continue
        W = items[i][0] & items[j][1]
        if pc(W) == 2:
            Z.add(W); continue
        y = elems(W)[0]; singles.add(y)
        S = items[i][0] if side(i, j) == 'A' else items[j][1]
        for q in elems(S & ~W): Z.add(W | (1 << q))
    return Z, singles


def place(items, U, Z, ghosts, d, rng, porder):
    phib = {}; nbrs = {}
    for Q in Z:
        p, q = elems(Q); nbrs.setdefault(p, []).append(q); nbrs.setdefault(q, []).append(p)
    for p in porder:
        if p in ghosts:
            phib[p] = [0] * d; continue
        cons = [tri.Jvec(phib[q]) for q in nbrs.get(p, []) if q in phib and any(phib[q])]
        basis = tri.nullspace(cons, d) if cons else [[int(r == c) for r in range(d)] for c in range(d)]
        if not basis:
            if (U >> p) & 1: return None
            phib[p] = [0] * d; continue
        v = [0] * d
        for bv in basis:
            c = rgf.rnd(rng); v = [x ^ mul(c, y) for x, y in zip(v, bv)]
        phib[p] = v
    for A, B in items:
        p, q = elems(A & B)
        if not tri.omega(phib[p], phib[q]): return None
    return phib


def solve(items, a, b, rng, budget_s=20.0, allow_B=True, relax=True):
    n = a + b - 2; F, X, U, Ts = info(items)
    Xl = elems(X); nonU = [x for x in Xl if not (U >> x) & 1]
    m = len(items); t0 = time.time(); tries = 0; k = 0
    sides = ("A", "B", "rand") if allow_B else ("A",)
    while time.time() - t0 < budget_s:
        k += 1
        order = tri.heuristic_order(items, U, rng, noise=0 if k == 1 else rng.choice([0.5, 2, 5, 20])) \
            if k % 2 else rng.sample(range(m), m)
        for sd in sides:
            cache = {}
            def side(i, j):
                if sd != "rand": return sd
                if (i, j) not in cache: cache[(i, j)] = rng.choice("AB")
                return cache[(i, j)]
            Z, singles = zero_pairs(items, order, side)
            if any(Q in Z for Q in Ts): continue
            forced = set(y for y in singles if not (U >> y) & 1)
            for ghosts in (set(), forced, forced | set(y for y in nonU if rng.random() < 0.3), set(nonU)):
                for d in range(n - n % 2, 1, -2):
                    tries += 1
                    porder = list(Xl); rng.shuffle(porder)
                    if rng.random() < 0.5: porder.sort(key=lambda p: 0 if (U >> p) & 1 else 1)
                    phib = place(items, U, Z, ghosts, d, rng, porder)
                    if phib is None: continue
                    st = bsharp_ok(items, phib, d, a)
                    if any(s is None for s in st): continue
                    if not relax and any(s != "span" for s in st): continue
                    # B-side arcs need phibar(Y_j) spanning at the target j
                    if sd != "A":
                        pos = {i: t for t, i in enumerate(order)}
                        okB = all(st[j] == "span" for i, j in tri.arcs_of(items)
                                  if pos[j] < pos[i] and pc(items[i][0] & items[j][1]) == 1 and side(i, j) == "B")
                        if not okB: continue
                    trio, nz = cverify(items, a, b, order, phib, d, rng)
                    return dict(ok=bool(trio and nz), e2e_tri=trio, e2e_det=nz, d=d, side=sd,
                                ghosts=sorted(ghosts), nindep=sum(s == "indep" for s in st), order=order,
                                tries=tries, sec=round(time.time() - t0, 2))
    return dict(ok=False, tries=tries, sec=round(time.time() - t0, 2))
