"""Agent L: fast library for Hole 2 (|X| >= n+2), numba over GF(2^16).

Field: GF(2^16) with modulus x^16+x^12+x^3+x+1 (primitivity asserted at import; differs from the
referee-3 and referee-4 moduli on purpose, so random-evaluation results are independent).

Meet matrix: Lemma J1 in its literal (G3) form with the Pluecker identity
    M_ij = sum_{Q subset A_i, |Q|=2, Q contains A_i&B_j} G(Q) * pi(X \\ ((A_i\\Q) u B_j))
where G(u,w) = F(phi u, phi w) and pi = Pluecker vector of ker(phi) (refereed: J1 / referee 4 1a).
This is cross-checked against referee-4's literal (G3) code in selftest().

Families: lists of (A, B) bitmasks on points 0..N-1.  Paths relative to this file.
"""
import os, sys, json, random
from itertools import combinations
import numpy as np
from numba import njit

HERE = os.path.dirname(os.path.abspath(__file__))
CAL = os.path.normpath(os.path.join(HERE, ".."))

POLY = 0x1100B  # x^16 + x^12 + x^3 + x + 1
QM = 65535
_EXP = np.zeros(2 * QM + 4, dtype=np.int64)
_LOG = np.zeros(65536, dtype=np.int64)
_x = 1
for _k in range(QM):
    _EXP[_k] = _x
    _LOG[_x] = _k
    _x <<= 1
    if _x & 0x10000:
        _x ^= POLY
assert _x == 1
_EXP[QM:2 * QM] = _EXP[:QM]
assert len(set(_EXP[:QM].tolist())) == QM, "modulus not primitive"
EXP, LOG = _EXP, _LOG


@njit
def gmul(a, b):
    if a == 0 or b == 0:
        return 0
    return EXP[LOG[a] + LOG[b]]


@njit
def ginv(a):
    return EXP[(QM - LOG[a]) % QM]


@njit
def gdet(M0):
    M = M0.copy()
    n = M.shape[0]
    d = 1
    for c in range(n):
        p = -1
        for r in range(c, n):
            if M[r, c] != 0:
                p = r
                break
        if p < 0:
            return 0
        if p != c:
            for k in range(n):
                t = M[c, k]; M[c, k] = M[p, k]; M[p, k] = t
        pv = M[c, c]
        d = gmul(d, pv)
        ip = ginv(pv)
        for r in range(c + 1, n):
            v = M[r, c]
            if v != 0:
                lf = LOG[gmul(v, ip)]
                for k in range(c, n):
                    x = M[c, k]
                    if x != 0:
                        M[r, k] ^= EXP[lf + LOG[x]]
    return d


@njit
def grank(M0):
    M = M0.copy()
    nr, nc = M.shape
    rk = 0
    for c in range(nc):
        p = -1
        for r in range(rk, nr):
            if M[r, c] != 0:
                p = r
                break
        if p < 0:
            continue
        if p != rk:
            for k in range(nc):
                t = M[rk, k]; M[rk, k] = M[p, k]; M[p, k] = t
        ip = ginv(M[rk, c])
        for r in range(rk + 1, nr):
            v = M[r, c]
            if v != 0:
                lf = LOG[gmul(v, ip)]
                for k in range(c, nc):
                    x = M[rk, k]
                    if x != 0:
                        M[r, k] ^= EXP[lf + LOG[x]]
        rk += 1
        if rk == nr:
            break
    return rk


@njit
def gmatmul(A, B):
    n, k = A.shape
    m = B.shape[1]
    C = np.zeros((n, m), dtype=np.int64)
    for i in range(n):
        for t in range(k):
            a = A[i, t]
            if a != 0:
                la = LOG[a]
                for j in range(m):
                    b = B[t, j]
                    if b != 0:
                        C[i, j] ^= EXP[la + LOG[b]]
    return C


@njit
def popc(x):
    c = 0
    while x:
        x &= x - 1
        c += 1
    return c


@njit
def _pl(V, R, e):
    """Pluecker coordinate: det of rows R (bitmask, |R| = e) of the N x e matrix V."""
    rows = np.empty(e, dtype=np.int64)
    t = 0
    r = R
    k = 0
    while r:
        if r & 1:
            rows[t] = k
            t += 1
        r >>= 1
        k += 1
    if t != e:
        return 0
    S = np.empty((e, e), dtype=np.int64)
    for i in range(e):
        for j in range(e):
            S[i, j] = V[rows[i], j]
    return gdet(S)


@njit
def meet_J1(Am, Bm, G, V, Xm):
    """Literal (G3) meet matrix with Pluecker minors (Lemma J1).  Am, Bm: int64 bitmasks."""
    m = Am.shape[0]
    N = G.shape[0]
    e = V.shape[1]
    M = np.zeros((m, m), dtype=np.int64)
    for i in range(m):
        A = Am[i]
        pts = np.empty(64, dtype=np.int64)
        na = 0
        for k in range(N):
            if (A >> k) & 1:
                pts[na] = k
                na += 1
        for j in range(m):
            B = Bm[j]
            W = A & B
            pw = popc(W)
            if pw > 2:
                continue
            s = 0
            for x in range(na):
                for y in range(x + 1, na):
                    u = pts[x]; w = pts[y]
                    Q = (1 << u) | (1 << w)
                    if (W & ~Q) != 0:
                        continue
                    g = G[u, w]
                    if g == 0:
                        continue
                    rest = A & ~Q
                    if rest & B:
                        continue
                    R = Xm & ~(rest | B)
                    p = _pl(V, R, e)
                    if p != 0:
                        s ^= gmul(g, p)
            M[i, j] = s
    return M


def rnd(rng):
    return rng.randrange(1, 65536)


def pc(x):
    return bin(x).count("1")


def el(x):
    out = []
    k = 0
    while x:
        if x & 1:
            out.append(k)
        x >>= 1
        k += 1
    return out


def bm(s):
    r = 0
    for x in s:
        r |= 1 << x
    return r


class Fam:
    def __init__(self, items):
        self.items = [(int(A), int(B)) for A, B in items]
        self.m = len(self.items)
        self.a = pc(self.items[0][0]); self.b = pc(self.items[0][1])
        self.n = self.a + self.b - 2
        X = U = 0
        for A, B in self.items:
            X |= A | B; U |= A & B
        self.Xm, self.U = X, U
        self.X = el(X)
        self.N = len(self.X)
        self.e = self.N - self.n
        self.T = [A & B for A, B in self.items]
        self.Tset = sorted(set(self.T))
        self.Am = np.array([A for A, B in self.items], dtype=np.int64)
        self.Bm = np.array([B for A, B in self.items], dtype=np.int64)
        self.Nmax = max(self.X) + 1

    def bad(self, W):
        return W == 0 or (pc(W) == 1 and (W & self.U) == W) or W in set(self.Tset)


def valid(items):
    Ts = set(A & B for A, B in items)
    a = pc(items[0][0]); b = pc(items[0][1])
    for A, B in items:
        if pc(A) != a or pc(B) != b or pc(A & B) != 2:
            return False
    if len(set(items)) != len(items):
        return False
    for i, (Ai, _) in enumerate(items):
        for j, (_, Bj) in enumerate(items):
            if i != j:
                W = Ai & Bj
                for t in Ts:
                    if W & ~t == 0:
                        return False
    return True


def rand_alt(n, rng, support=None):
    F = np.zeros((n, n), dtype=np.int64)
    if support is None:
        for i in range(n):
            for j in range(i + 1, n):
                F[i, j] = F[j, i] = rnd(rng)
    else:
        for (i, j) in support:
            v = rnd(rng)
            F[i, j] = F[j, i] = v
    return F


def phi_K(fam, K, rng, P=None):
    """phi = [I | P] with identity on the n-set K (bitmask).  Returns phi (n x Nmax), V (Nmax x e),
    pos (point -> coordinate)."""
    Kl = el(K); n = fam.n
    assert len(Kl) == n, (len(Kl), n)
    pos = {u: t for t, u in enumerate(Kl)}
    O = [x for x in fam.X if x not in pos]
    Nn = fam.Nmax
    phi = np.zeros((n, Nn), dtype=np.int64)
    for u in Kl:
        phi[pos[u], u] = 1
    V = np.zeros((Nn, len(O)), dtype=np.int64)
    for t, z in enumerate(O):
        col = P[z] if P is not None and z in P else [rnd(rng) for _ in range(n)]
        for r in range(n):
            phi[r, z] = col[r]
            V[Kl[r], t] = col[r]
        V[z, t] = 1
    return phi, V, pos, O


def G_from(phi, F):
    return gmatmul(gmatmul(phi.T.copy(), F), phi)


def M_of(fam, phi, F, V):
    G = G_from(phi, F)
    return meet_J1(fam.Am, fam.Bm, G, V, fam.Xm)


def generic_det(fam, rng, tries=2):
    """det M at a random (phi, F); phi = [I|P] on a random n-set K (WLOG up to GL_n)."""
    for _ in range(tries):
        K = bm(rng.sample(fam.X, fam.n))
        phi, V, pos, O = phi_K(fam, K, rng)
        F = rand_alt(fam.n, rng)
        d = gdet(M_of(fam, phi, F, V))
        if d:
            return d
    return 0


def TK_support(fam, K, pos, extra=()):
    sup = []
    for P in list(fam.Tset) + list(extra):
        if P & ~K == 0:
            u, w = el(P)
            sup.append((pos[u], pos[w]))
    return sup


def NK_det(fam, K, rng, tries=2, extra=(), block=None):
    """det of the T_K-top meet matrix N_K (Lemma N1 form): phi = [I|P], F supported on T_K (+extra)."""
    for _ in range(tries):
        phi, V, pos, O = phi_K(fam, K, rng)
        F = rand_alt(fam.n, rng, TK_support(fam, K, pos, extra))
        M = M_of(fam, phi, F, V)
        if block is not None:
            M = M[np.ix_(block, block)]
        d = gdet(M)
        if d:
            return d
    return 0


def nsets(fam):
    for O in combinations(fam.X, fam.e):
        yield fam.Xm & ~bm(O), O


def f_ab(a, b):
    from math import comb
    a, b = min(a, b), max(a, b)
    return sum(2 ** (c - 2) * comb(a + b - 2 * c, a - c) for c in range(2, a + 1))


def sccs(m, adj):
    sys.setrecursionlimit(100000)
    idx = [None] * m; low = [0] * m; on = [False] * m; st = []; out = []; c = [0]

    def sc(v):
        idx[v] = low[v] = c[0]; c[0] += 1; st.append(v); on[v] = True
        for w in adj[v]:
            if idx[w] is None:
                sc(w); low[v] = min(low[v], low[w])
            elif on[w]:
                low[v] = min(low[v], idx[w])
        if low[v] == idx[v]:
            comp = []
            while True:
                w = st.pop(); on[w] = False; comp.append(w)
                if w == v:
                    break
            out.append(sorted(comp))
    for v in range(m):
        if idx[v] is None:
            sc(v)
    return out


def tgraph_info(fam):
    deg = {}
    for P in fam.Tset:
        for u in el(P):
            deg[u] = deg.get(u, 0) + 1
    # components
    par = {u: u for u in deg}

    def fd(u):
        while par[u] != u:
            par[u] = par[par[u]]; u = par[u]
        return u
    for P in fam.Tset:
        u, w = el(P); par[fd(u)] = fd(w)
    comps = {}
    for u in deg:
        comps.setdefault(fd(u), []).append(u)
    return deg, sorted(comps.values(), key=len)


def p6_pair(items):
    Ts = {A & B for A, B in items}
    for P in Ts:
        p, q = el(P); ok = True
        for A, B in items:
            T = A & B
            if T == P:
                continue
            S = A & ~T; C = B & ~T
            if not (((S >> p) & 1 and (C >> q) & 1) or ((S >> q) & 1 and (C >> p) & 1)):
                ok = False; break
        if ok:
            return P
    return None


def selftest(seed=1, reps=3):
    """cross-check meet_J1 against referee-4's literal (G3) code (n x n minors of phi, no Pluecker),
    run in THIS field by patching r4lib's tables."""
    sys.path.insert(0, os.path.join(CAL, "referee4"))
    import r4lib as R4
    R4.EXP = [int(x) for x in EXP]; R4.LOG = [int(x) for x in LOG]
    rng = random.Random(seed)
    from gen_l import greedy_family
    nchk = nent = 0
    for (a, b, e) in [(3, 3, 2), (3, 4, 2), (4, 4, 2), (3, 4, 3), (4, 5, 2), (4, 4, 3)]:
        for t in range(reps):
            items = greedy_family(a, b, a + b - 2 + e, rng, tgraph=("random" if t % 2 else "pm"))
            fam = Fam(items)
            if fam.e < 1:
                continue
            K = bm(rng.sample(fam.X, fam.n))
            phi, V, pos, O = phi_K(fam, K, rng)
            F = rand_alt(fam.n, rng)
            M = M_of(fam, phi, F, V)
            f4 = R4.Fam([(el(A), el(B)) for A, B in items])
            ph4 = {p: [int(phi[r, p]) for r in range(fam.n)] for p in fam.X}
            F4 = [[int(x) for x in row] for row in F]
            M4 = np.array(R4.meet_literal(f4, ph4, F4), dtype=np.int64)
            # one global constant c (J1): find it from a nonzero entry
            nz = np.argwhere(M4 != 0)
            if len(nz) == 0:
                assert (M == 0).all(); continue
            i0, j0 = nz[0]
            assert M[i0, j0] != 0
            c = gmul(int(M4[i0, j0]), ginv(int(M[i0, j0])))
            for i in range(fam.m):
                for j in range(fam.m):
                    assert gmul(c, int(M[i, j])) == M4[i, j], (i, j)
                    nent += 1
            nchk += 1
    return nchk, nent


if __name__ == "__main__":
    print("selftest families, entries:", selftest())
