"""Referee round 5: own helpers on top of the independent referee-4 field / det / literal (G3) code.

Uses only compute/calbet/referee4/r4lib.py (GF(2^16) with modulus x^16+x^5+x^3+x^2+1, det, rank,
literal validity, literal (G3) meet matrix, data loaders).  Everything below is written from the
statements in CALBET_I / CALBET_K / CALBET_L, not from the agents' code.  Paths are relative.
"""
import os, sys, random
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "referee4")))
from r4lib import (mul, inv, det, rank, nullspace, Fam, valid, meet_literal, f_ab, rnd, binom,
                   load_jsonl, load_cores, canon, sccs, acyclic, CAL)


def fs(*a):
    return frozenset(a)


def powe(x, k):
    r = 1
    for _ in range(k):
        r = mul(r, x)
    return r


# ---------------------------------------------------------------- polynomial interpolation in eps
def interp(xs, ys):
    """coefficients of the poly of degree < len(xs) through the points (GF(2^16)), Lagrange."""
    n = len(xs)
    poly = [0] * n
    for k in range(n):
        # basis poly prod_{j != k} (X - x_j) / (x_k - x_j)
        num = [1]
        den = 1
        for j in range(n):
            if j == k:
                continue
            new = [0] * (len(num) + 1)
            for d, c in enumerate(num):
                if c:
                    new[d + 1] ^= c
                    new[d] ^= mul(c, xs[j])
            num = new
            den = mul(den, xs[k] ^ xs[j])
        s = mul(ys[k], inv(den))
        for d, c in enumerate(num):
            if c:
                poly[d] ^= mul(c, s)
    return poly


def eps_poly(fun, deg, rng):
    xs = []
    while len(xs) < deg + 1:
        e = rnd(rng)
        if e not in xs:
            xs.append(e)
    return interp(xs, [fun(e) for e in xs])


def low_order(poly):
    for k, c in enumerate(poly):
        if c:
            return k
    return None


# ---------------------------------------------------------------- PM (Hole 1) model
def pm_of(N):
    return [fs(2 * k, 2 * k + 1) for k in range(N // 2)]


def partner_pm(u):
    return u ^ 1


def strong_ok(A, B, A2, B2, PMset):
    """strong conditions both ways between two items (A,B), (A2,B2)"""
    for W in (A & B2, A2 & B):
        if len(W) < 2 or W in PMset:
            return False
    return True


def strong_valid(items, PMset):
    for i, (A, B) in enumerate(items):
        if len(A & B) != 2 or (A & B) not in PMset:
            return False
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            if not strong_ok(items[i][0], items[i][1], items[j][0], items[j][1], PMset):
                return False
    return len(set(items)) == len(items)


def pm_candidates(a, b, N, T=None, r=None):
    X = list(range(N))
    out = []
    for Tp in pm_of(N):
        if T is not None and Tp != T:
            continue
        rest = [u for u in X if u not in Tp]
        for rr in rest:
            if r is not None and rr != r:
                continue
            rest2 = [u for u in rest if u != rr]
            for S in combinations(rest2, a - 2):
                C = [u for u in rest2 if u not in S]
                out.append((Tp | frozenset(S), Tp | frozenset(C)))
    return out


def greedy_pm(a, b, rng, cand=None, order_key=None, mmax=None, start=None):
    N = a + b - 1
    PMset = set(pm_of(N))
    if cand is None:
        cand = pm_candidates(a, b, N)
    cand = list(cand)
    if order_key is None:
        rng.shuffle(cand)
    else:
        cand.sort(key=lambda it: order_key(it, rng))
    items = list(start) if start else []
    for A, B in cand:
        if (A, B) in items:
            continue
        if all(strong_ok(A, B, A2, B2, PMset) for A2, B2 in items):
            items.append((A, B))
            if mmax and len(items) >= mmax:
                break
    return items


def classes_pm(items, x):
    """CALBET_I classes for orientation x of P = {x, x^1}"""
    xp = x ^ 1
    P = fs(x, xp)
    cl = []
    for A, B in items:
        T = A & B
        if T == P:
            cl.append("Pi")
        elif x in A and x not in B and xp in B and xp not in A:
            cl.append("al")
        elif xp in A and xp not in B and x in B and x not in A:
            cl.append("be")
        else:
            cl.append("o")
    return cl


def M0_own(items, x, ap, beta, N, drop_ba=True):
    """Own M_0(x): computed from labels, with asserted directions (CALBET_I Def. M_0)."""
    xp = x ^ 1
    cl = classes_pm(items, x)
    hard = [i for i in range(len(items)) if cl[i] != "o"]
    K = [w for w in range(N) if w not in (x, xp)]
    sig = 0
    for w in K:
        sig ^= ap[w]
    M = [[0] * len(hard) for _ in hard]
    for a_, i in enumerate(hard):
        Ai = items[i][0]
        for b_, j in enumerate(hard):
            if i == j:
                M[a_][b_] = sig if cl[i] == "Pi" else beta[(items[i][0] & items[i][1])]
                continue
            W = Ai & items[j][1]
            if len(W) != 2:
                continue
            if x in W:
                (u,) = W - {x}
                assert (cl[i], cl[j]) in (("Pi", "be"), ("al", "Pi"), ("al", "be")), (cl[i], cl[j])
                M[a_][b_] = ap[u]
            elif xp in W:
                (u,) = W - {xp}
                assert (cl[i], cl[j]) in (("Pi", "al"), ("be", "Pi"), ("be", "al")), (cl[i], cl[j])
                if (cl[i], cl[j]) == ("be", "al") and drop_ba:
                    continue
                M[a_][b_] = beta[fs(u, u ^ 1)]
    return M, hard, cl


def rand_ab(N, P, rng):
    K = [w for w in range(N) if w not in P]
    ap = {w: rnd(rng) for w in K}
    beta = {Q: rnd(rng) for Q in pm_of(N) if Q != P}
    return ap, beta


def h_eps_own(N, x, eps, ap, beta):
    xp = x ^ 1
    K = [w for w in range(N) if w not in (x, xp)]
    sig = 0
    for w in K:
        sig ^= ap[w]
    h = {}
    for w in K:
        wb = w ^ 1
        Q = fs(w, wb)
        h[fs(x, w)] = mul(eps, ap[w])
        h[fs(xp, w)] = beta[Q] ^ mul(eps, ap[wb])
        h[Q] = beta[Q] ^ mul(eps, ap[w] ^ ap[wb])
    h[fs(x, xp)] = mul(eps, sig)
    return h


def zsums(N, h):
    s = [0] * N
    for e, val in h.items():
        for u in e:
            s[u] ^= val
    return all(v == 0 for v in s)


def H_own(items, h):
    m = len(items)
    H = [[0] * m for _ in range(m)]
    for i in range(m):
        Ai = items[i][0]
        for j in range(m):
            if i == j:
                H[i][i] = h.get(items[i][0] & items[i][1], 0)
            else:
                W = Ai & items[j][1]
                if len(W) == 2:
                    H[i][j] = h.get(W, 0)
    return H


def phiF_from_hv(N, h, v):
    """(phi, F) with ker phi = <v> and F(phi u, phi w) = G(u,w) = h(u,w)/(v_u v_w) (char 2)."""
    n = N - 1
    u0 = N - 1
    G = {}
    for e, val in h.items():
        u, w = sorted(e)
        G[(u, w)] = G[(w, u)] = mul(val, inv(mul(v[u], v[w])))
    phi = {}
    for u in range(n):
        vec = [0] * n
        vec[u] = 1
        phi[u] = vec
    iv = inv(v[u0])
    phi[u0] = [mul(iv, v[u]) for u in range(n)]
    F = [[G.get((r, c), 0) if r != c else 0 for c in range(n)] for r in range(n)]
    # assert phi v = 0
    for r in range(n):
        s = mul(v[r], 1) ^ mul(v[u0], phi[u0][r])
        assert s == 0
    return phi, F


def literal_det_from_h(items, N, h, rng, v=None):
    if v is None:
        v = [rnd(rng) for _ in range(N)]
    phi, F = phiF_from_hv(N, h, v)
    fam = Fam(items)
    # make sure all N points are present in phi (meet_literal uses phi[c])
    return det(meet_literal(fam, phi, F))


# ---------------------------------------------------------------- general excess model
def gen_family(a, b, N, edges, rng, tries=6000, mmax=None, seed_each_edge=True, cand=None):
    """greedy random valid family on range(N) with T's among 'edges'; validity against the
    down-set of the edge set (stronger), then literal check by caller."""
    X = list(range(N))
    Eset = set(frozenset(e) for e in edges)
    U = set()
    for e in Eset:
        U |= e

    def bad(W):
        return len(W) == 0 or (len(W) == 1 and W <= U) or any(W <= e for e in Eset if len(W) <= 2)

    def ok(A, B, items):
        for A2, B2 in items:
            if bad(A & B2) or bad(A2 & B):
                return False
            if (A, B) == (A2, B2):
                return False
        return True

    def rand_item(T):
        rest = [u for u in X if u not in T]
        rng.shuffle(rest)
        S = frozenset(rest[:a - 2])
        C = frozenset(rest[a - 2:a - 2 + b - 2])
        return (T | S, T | C)

    items = []
    El = [frozenset(e) for e in edges]
    if seed_each_edge:
        for T in El:
            for _ in range(200):
                it = rand_item(T)
                if ok(it[0], it[1], items):
                    items.append(it)
                    break
    if cand is not None:
        cl = list(cand)
        rng.shuffle(cl)
        for A, B in cl:
            if ok(A, B, items):
                items.append((A, B))
                if mmax and len(items) >= mmax:
                    break
    else:
        for _ in range(tries):
            it = rand_item(rng.choice(El))
            if ok(it[0], it[1], items):
                items.append(it)
                if mmax and len(items) >= mmax:
                    break
    return items


def random_graph(N, rng, kind):
    X = list(range(N))
    rng.shuffle(X)
    if kind == "pm":
        E = [fs(X[k], X[k + 1]) for k in range(0, N - 1, 2)]
        if N % 2:
            E.append(fs(X[-1], X[0]))
        return E
    if kind == "pmx":
        E = [fs(X[k], X[k + 1]) for k in range(0, N - 1, 2)]
        if N % 2:
            E.append(fs(X[-1], X[0]))
        for _ in range(rng.randrange(1, 3)):
            u, w = rng.sample(range(N), 2)
            E.append(fs(u, w))
        return list(set(E))
    if kind == "partial":   # U != X
        k = rng.randrange(max(2, N // 2), N - 1)
        Y = X[:k]
        E = set()
        for i in range(1, k):
            E.add(fs(Y[i], Y[rng.randrange(i)]))
        return list(E)
    # random edge cover
    E = set()
    for i in range(1, N):
        E.add(fs(X[i], X[rng.randrange(i)]))
    for _ in range(rng.randrange(0, N // 2)):
        u, w = rng.sample(range(N), 2)
        E.add(fs(u, w))
    return list(E)


def NK_phiF(fam, K, rng, g=None, p=None, Fsupport=None):
    """phi = [I_K | p_z], F = sum_{Q in support} g_Q e_Q^* (support defaults to T-pairs inside K)."""
    K = sorted(K)
    idx = {k: r for r, k in enumerate(K)}
    n = len(K)
    phi = {}
    for k in K:
        vv = [0] * n
        vv[idx[k]] = 1
        phi[k] = vv
    if p is None:
        p = {}
    for z in fam.X:
        if z not in idx:
            if z not in p:
                p[z] = [rnd(rng) for _ in range(n)]
            phi[z] = p[z]
    Ks = set(K)
    if Fsupport is None:
        Fsupport = [Q for Q in fam.Tset if Q <= Ks]
    if g is None:
        g = {}
    for Q in Fsupport:
        if Q not in g:
            g[Q] = rnd(rng)
    F = [[0] * n for _ in range(n)]
    for Q in Fsupport:
        u, w = sorted(Q)
        F[idx[u]][idx[w]] ^= g[Q]
        F[idx[w]][idx[u]] ^= g[Q]
    return phi, F, g, p


def plucker_R(fam, K, p, R):
    """pi(R) for phi = [I_K | p] (complementary minor): det of columns X - R."""
    K = sorted(K)
    n = len(K)
    cols = [c for c in fam.X if c not in R]
    idx = {k: r for r, k in enumerate(K)}
    mat = []
    for r in range(n):
        row = []
        for c in cols:
            if c in idx:
                row.append(1 if idx[c] == r else 0)
            else:
                row.append(p[c][r])
        mat.append(row)
    return det(mat)
