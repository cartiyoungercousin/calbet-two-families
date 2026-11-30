"""Own implementation of CALBET_I objects (|X| = n+1, U = X): Lemma V, h_eps, M_0(x), P6-det."""
import random
from itertools import combinations
from r4lib import *


def pair(u, w):
    return frozenset((u, w))


def r_of(fam, i, j):
    """the point outside A_i u B_j (|X| = n+1)"""
    Z = frozenset(fam.X) - (fam.items[i][0] | fam.items[j][1])
    return Z


def H_matrix(fam, h):
    m = fam.m
    H = [[0] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            if i == j:
                H[i][i] = h.get(fam.T[i], 0)
            else:
                W = fam.W(i, j)
                if len(W) == 2:
                    H[i][j] = h.get(W, 0)
                else:
                    assert len(W) >= 3, "label of size < 2 in an n+1, U=X family"
    return H


def random_cycle_space(X, rng, support=None):
    """random h with all vertex sums 0 on the complete graph on X (or on a given edge set)."""
    X = list(X)
    h = {}
    if support is None:
        u0 = X[0]
        for u, w in combinations(X[1:], 2):
            lam = rnd(rng)
            for e in (pair(u0, u), pair(u, w), pair(u0, w)):
                h[e] = h.get(e, 0) ^ lam
        return h
    # cycle space of a graph: combination of fundamental cycles
    E = [frozenset(e) for e in support]
    par = {}
    def find(a):
        while par.get(a, a) != a:
            a = par[a]
        return a
    tree = {x: [] for x in X}
    non = []
    for e in E:
        u, w = sorted(e)
        ru, rw = find(u), find(w)
        if ru != rw:
            par[ru] = rw
            tree[u].append(w); tree[w].append(u)
        else:
            non.append(e)
    def path(s, t):
        prev = {s: None}
        st = [s]
        while st:
            v = st.pop()
            for w in tree[v]:
                if w not in prev:
                    prev[w] = v; st.append(w)
        out = []
        v = t
        while prev[v] is not None:
            out.append(pair(v, prev[v])); v = prev[v]
        return out
    for e in non:
        u, w = sorted(e)
        lam = rnd(rng)
        for f in [e] + path(u, w):
            h[f] = h.get(f, 0) ^ lam
    return h


def vertex_sums_zero(X, h):
    s = {x: 0 for x in X}
    for e, v in h.items():
        for x in e:
            s[x] ^= v
    return all(v == 0 for v in s.values())


def phiF_from_Gv(fam, G, v):
    """phi : k^X -> k^n with kernel <v>, F with F(phi u, phi w) = G(u,w); requires G v = 0."""
    X = fam.X
    n = fam.n
    u0 = X[0]
    others = X[1:]
    assert len(others) == n
    idx = {u: r for r, u in enumerate(others)}
    phi = {}
    for u in others:
        e = [0] * n; e[idx[u]] = 1
        phi[u] = e
    iv = inv(v[u0])
    phi[u0] = [mul(iv, v[u]) for u in others]
    F = [[G.get((u, w), 0) for w in others] for u in others]
    # assert F(phi u, phi w) = G(u, w)
    def Fv(a, b):
        s = 0
        for r in range(n):
            if a[r]:
                t = 0
                for c in range(n):
                    if b[c]:
                        t ^= mul(F[r][c], b[c])
                s ^= mul(a[r], t)
        return s
    for u in X:
        for w in X:
            assert Fv(phi[u], phi[w]) == G.get((u, w), 0)
    c = iv  # det phi(X - r) = c * v(r): for r = u0, det = 1 = c v(u0)
    return phi, F, c


def h_eps(fam, x, eps, ap, beta):
    """pair-star h_eps for T-pair P = {x, x'} (PM).  ap: dict w -> a'_w (w in K); beta: dict Q -> beta_Q"""
    xp = partner(fam, x)
    K = [w for w in fam.X if w not in (x, xp)]
    sig = 0
    for w in K:
        sig ^= ap[w]
    h = {}
    for w in K:
        wb = partner(fam, w)
        Q = pair(w, wb)
        h[pair(x, w)] = mul(eps, ap[w])
        h[pair(xp, w)] = beta[Q] ^ mul(eps, ap[wb])
        h[Q] = beta[Q] ^ mul(eps, ap[w] ^ ap[wb])
    h[pair(x, xp)] = mul(eps, sig)
    return h


def partner(fam, u):
    for t in fam.Tset:
        if u in t:
            (w,) = t - {u}
            return w
    raise KeyError(u)


def classes(fam, x):
    xp = partner(fam, x)
    P = pair(x, xp)
    cl = {}
    for i in range(fam.m):
        if fam.T[i] == P:
            cl[i] = "Pi"
        elif x in fam.S[i] and xp in fam.C[i]:
            cl[i] = "al"
        elif x in fam.C[i] and xp in fam.S[i]:
            cl[i] = "be"
        else:
            cl[i] = "o"
    return cl


def M0(fam, x, ap, beta, drop_ba=True):
    """M_0(x) on hard items (Pi, alpha, beta), as defined in CALBET_I section 3."""
    xp = partner(fam, x)
    cl = classes(fam, x)
    hard = [i for i in range(fam.m) if cl[i] != "o"]
    K = [w for w in fam.X if w not in (x, xp)]
    sig = 0
    for w in K:
        sig ^= ap[w]
    M = [[0] * len(hard) for _ in hard]
    for a_, i in enumerate(hard):
        for b_, j in enumerate(hard):
            if i == j:
                M[a_][b_] = sig if cl[i] == "Pi" else beta[fam.T[i]]
                continue
            W = fam.W(i, j)
            if len(W) != 2:
                continue
            if x in W:
                (u,) = W - {x}
                if (cl[i], cl[j]) in (("Pi", "be"), ("al", "Pi"), ("al", "be")):
                    M[a_][b_] = ap[u]
            elif xp in W:
                (u,) = W - {xp}
                if (cl[i], cl[j]) in (("Pi", "al"), ("be", "Pi")):
                    M[a_][b_] = beta[pair(u, partner(fam, u))]
                elif (cl[i], cl[j]) == ("be", "al") and not drop_ba:
                    M[a_][b_] = beta[pair(u, partner(fam, u))]
    return M, hard, cl


def interpolate(xs, ys):
    """coefficients c_0..c_{d} of the unique poly of degree < len(xs) through (xs, ys), GF(2^16)."""
    n = len(xs)
    # Newton divided differences
    coef = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            num = coef[i] ^ coef[i - 1]
            den = xs[i] ^ xs[i - j]
            coef[i] = mul(num, inv(den))
    # expand Newton form
    poly = [0] * n
    for k in range(n - 1, -1, -1):
        # poly = poly * (X - xs[k]) + coef[k]
        new = [0] * n
        for d in range(n - 1):
            if poly[d]:
                new[d + 1] ^= poly[d]
                new[d] ^= mul(poly[d], xs[k])
        new[0] ^= coef[k]
        poly = new
    return poly


def poly_in_eps(fam, build_h, deg, rng):
    xs = []
    while len(xs) < deg + 1:
        e = rnd(rng)
        if e not in xs:
            xs.append(e)
    ys = [det(H_matrix(fam, build_h(e))) for e in xs]
    return interpolate(xs, ys)
