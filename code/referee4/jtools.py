"""Own implementation of the regime-alpha objects of CALBET_J (from the statements, not the code)."""
import random
from itertools import combinations
from r4lib import *


def regime_alpha_K(fam):
    """all n-sets K containing U whose outside points are non-U (regime alpha)"""
    U = fam.U
    if len(U) > fam.n:
        return []
    rest = [x for x in fam.X if x not in U]
    need = fam.n - len(U)
    return [frozenset(U) | frozenset(c) for c in combinations(rest, need)]


def DK_arcs(fam, K):
    """D_K: i -> j (i != j) iff |A_i & B_j| <= 2 and (A_i & B_j) - K nonempty"""
    arcs = {i: [] for i in range(fam.m)}
    for i in range(fam.m):
        for j in range(fam.m):
            if i != j:
                W = fam.W(i, j)
                if len(W) <= 2 and (W - K):
                    arcs[i].append(j)
    return arcs


def J_items(fam, K):
    O = set(fam.X) - set(K)
    return [i for i in range(fam.m) if (fam.S[i] & O) and (fam.C[i] & O)]


def cyclic_blocks(fam, K):
    arcs = DK_arcs(fam, K)
    out = []
    for c in sccs(list(range(fam.m)), arcs):
        if len(c) > 1:
            out.append(c)
    return out, arcs


def pxy(p, z, k):
    return p[z].get(k, 0)


def wedge2(p, x, y, R):
    r, s = sorted(R)
    return mul(p[x].get(r, 0), p[y].get(s, 0)) ^ mul(p[x].get(s, 0), p[y].get(r, 0))


def point(fam, K, rng, gsupp=None, psupp=None):
    """random point: g on gsupp (default T_K), p_z on psupp[z] (default all of K)."""
    K = sorted(K)
    TK = [P for P in fam.Tset if P <= set(K)]
    if gsupp is None:
        gsupp = TK
    g = {P: (rnd(rng) if P in gsupp else 0) for P in TK}
    O = [z for z in fam.X if z not in set(K)]
    p = {}
    for z in O:
        sup = K if psupp is None or z not in psupp else psupp[z]
        p[z] = {k: (rnd(rng) if k in sup else 0) for k in K}
    return g, p


def NK(fam, K, g, p):
    rng = random.Random(0)
    Ks = sorted(K)
    pl = {z: [p[z].get(k, 0) for k in Ks] for z in p}
    phi, F, _, _ = NK_point(fam, K, rng, g=g, p=pl)
    return meet_literal(fam, phi, F)


def split_formulas(fam, K, g, p):
    """J5: for regime alpha, e = 2.  returns dict (i,j) -> formula value for i,j in J, and the
    non-J diagonal formula g_T * pi(R_i)."""
    Ks = sorted(K)
    Kset = set(K)
    O = sorted(set(fam.X) - Kset)
    assert len(O) == 2
    x, y = O
    G = {}
    for P, v in g.items():
        u, w = sorted(P)
        G[(u, w)] = G[(w, u)] = v
    def q(z, u):
        s = 0
        for w in Ks:
            gv = G.get((u, w), 0)
            if gv:
                s ^= mul(gv, p[z].get(w, 0))
        return s
    J = J_items(fam, K)
    typ = {}
    for i in J:
        typ[i] = "xy" if x in fam.S[i] else "yx"
    a_ = {i: fam.items[i][0] & Kset for i in range(fam.m)}
    b_ = {i: fam.items[i][1] & Kset for i in range(fam.m)}
    out = {}
    for i in J:
        out[(i, i)] = mul(g[fam.T[i]], wedge2(p, x, y, fam.R[i] & Kset))
        for j in J:
            if i == j:
                continue
            if typ[i] == typ[j]:
                out[(i, j)] = 0
                continue
            z = x if typ[i] == "xy" else y
            ab = a_[i] & b_[j]
            if len(ab) >= 2:
                out[(i, j)] = 0
            elif len(ab) == 1:
                (w,) = ab
                (r,) = Kset - (a_[i] | b_[j])
                out[(i, j)] = mul(q(z, w), p[z].get(r, 0))
            else:
                assert (a_[i] | b_[j]) == Kset
                s = 0
                for P, v in g.items():
                    if len(P & a_[i]) == 1 and v:
                        u, w = sorted(P)
                        s ^= mul(v, mul(p[z].get(u, 0), p[z].get(w, 0)))
                out[(i, j)] = s
    # non-J diagonal: g_T * pi(R_i), pi from kernel of [I | p_x p_y]
    def pi(R):
        R = sorted(R)
        if R == [x, y]:
            return 1
        inK = [r for r in R if r in Kset]
        if len(inK) == 2:
            return wedge2(p, x, y, frozenset(inK))
        (r,) = inK
        (zz,) = [t for t in R if t not in Kset]
        other = y if zz == x else x
        return p[other].get(r, 0)
    nonJ = {}
    for i in range(fam.m):
        if i not in J:
            nonJ[i] = mul(g.get(fam.T[i], 0), pi(fam.R[i]))
    return out, nonJ, typ, (x, y)


def z_arc_monomials(fam, K, C, z, typ, xy):
    """for a block C, the z-arcs inside C and their monomial point sets (g restricted to T_C)"""
    x, y = xy
    Kset = set(K)
    TC = set(fam.T[l] for l in C)
    src = "xy" if z == x else "yx"
    arcs = {}
    for i in C:
        if typ[i] != src:
            continue
        ai = fam.items[i][0] & Kset
        for j in C:
            if j == i or typ[j] == src:
                continue
            bj = fam.items[j][1] & Kset
            ab = ai & bj
            if len(ab) >= 2:
                continue
            mons = []
            if len(ab) == 1:
                (w,) = ab
                (r,) = Kset - (ai | bj)
                for P in TC:
                    if w in P:
                        (u,) = P - {w}
                        mons.append(frozenset((u, r)))
            else:
                for P in TC:
                    if len(P & ai) == 1:
                        mons.append(frozenset(P))
            arcs[(i, j)] = mons
    return arcs


def other_arcs(fam, K, C, z, typ, xy):
    """arcs carrying the other point inside C (possible-support)"""
    x, y = xy
    zz = y if z == x else x
    src = "xy" if zz == x else "yx"
    Kset = set(K)
    out = []
    for i in C:
        if typ[i] != src:
            continue
        ai = fam.items[i][0] & Kset
        for j in C:
            if j != i and typ[j] != src:
                if len(ai & (fam.items[j][1] & Kset)) <= 1:
                    out.append((i, j))
    return out


def J4_cert_ok(fam, K, C, z, Sig, typ, xy, mode="one"):
    """hypothesis check of Theorem J4 (one-sided / tri)."""
    Kset = set(K)
    for i in C:
        if not (fam.R[i] & Kset & Sig):
            return False
    zarcs = z_arc_monomials(fam, K, C, z, typ, xy)
    alive = [(i, j) for (i, j), mons in zarcs.items() if any(mo <= Sig for mo in mons)]
    if mode == "one":
        return not alive
    arcs = {i: [] for i in C}
    for (i, j) in alive + other_arcs(fam, K, C, z, typ, xy):
        arcs[i].append(j)
    return acyclic(C, arcs)


def J4_special_det(fam, K, C, z, Sig, rng):
    """literal block det at the special point of the J4 proof; also returns whether the z-arc
    entries vanish and whether the block is triangular in some order."""
    TC = set(fam.T[l] for l in C)
    g, p = point(fam, K, rng, gsupp=TC, psupp={z: Sig})
    N = NK(fam, K, g, p)
    sub = [[N[i][j] for j in C] for i in C]
    d = det(sub)
    arcs = {i: [j for j in C if j != i and N[i][j]] for i in C}
    tri = acyclic(C, arcs)
    diag = all(N[i][i] for i in C)
    return d, tri, diag


def J4_two_sided_ok(fam, K, C, Sx, Sy, typ, xy):
    x, y = xy
    Kset = set(K)
    for i in C:
        r, s = sorted(fam.R[i] & Kset)
        if not ((r in Sx and s in Sy) or (s in Sx and r in Sy)):
            return False
    arcs = {i: [] for i in C}
    for z, Sg in ((x, Sx), (y, Sy)):
        for (i, j), mons in z_arc_monomials(fam, K, C, z, typ, xy).items():
            if any(mo <= Sg for mo in mons):
                arcs[i].append(j)
    return acyclic(C, arcs)
