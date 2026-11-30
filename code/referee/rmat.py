"""Referee: the test matrices M (meet form), M' (C1), N_K (O'/O3) and the Theorem U construction."""
import random
import sys
from itertools import combinations
import rgf, rfam
from rfam import pc, elems

mul = rgf.mul
sys.setrecursionlimit(10000)


def Fval(F, x, y):
    """alternating form F (dict {(p,q): coef}, p<q) on vectors x,y; char 2: F(x,y)=sum F_pq(x_p y_q + x_q y_p)."""
    s = 0
    for (p, q), c in F.items():
        t = mul(x[p], y[q]) ^ mul(x[q], y[p])
        if t:
            s ^= mul(c, t)
    return s


def det_cols(cols, n):
    return rgf.det([[cols[c][r] for c in range(n)] for r in range(n)])


class Ctx:
    def __init__(self, fam, a, b, phi):
        self.fam, self.a, self.b, self.n = fam, a, b, a + b - 2
        self.phi = phi  # dict point -> vector (len n)
        self.dcache = {}
        self.tcache = {}

    def detZ(self, Z):
        d = self.dcache.get(Z)
        if d is None:
            cols = [self.phi[z] for z in elems(Z)]
            assert len(cols) == self.n
            d = det_cols(cols, self.n)
            self.dcache[Z] = d
        return d

    def meet_terms(self, i, j):
        """list of (Q=(u,v), det((A_i minus Q) union B_j)) over Q in A_i, |Q|=2, Q containing A_i & B_j."""
        key = (i, j)
        if key in self.tcache:
            return self.tcache[key]
        A, _ = self.fam.items[i]
        _, B = self.fam.items[j]
        X = A & B
        out = []
        if pc(X) <= 2:
            for Q in combinations(elems(A), 2):
                qm = rfam.bits(Q)
                if X & ~qm:
                    continue
                Z = (A & ~qm) | B
                d = self.detZ(Z)
                if d:
                    out.append((Q, d))
        self.tcache[key] = out
        return out

    def M(self, F):
        m = self.fam.m
        Mx = [[0] * m for _ in range(m)]
        for i in range(m):
            for j in range(m):
                s = 0
                for (u, v), d in self.meet_terms(i, j):
                    fv = Fval(F, self.phi[u], self.phi[v])
                    if fv:
                        s ^= mul(fv, d)
                Mx[i][j] = s
        return Mx


def random_phi(rng, N, n):
    return {x: [rgf.rnd(rng) for _ in range(n)] for x in range(N)}


def random_F(rng, n):
    return {P: rgf.rnd(rng) for P in combinations(range(n), 2)}


def Mprime(fam, a, b, phi, lam):
    """M'_ij = omega ^ phi(S_i) ^ phi(C_j), omega = sum_P lam_P phi(P) over P in T (lam: {Pmask: coef})."""
    n = a + b - 2
    m = fam.m
    S = [A & ~B for A, B in fam.items]
    C = [B & ~A for A, B in fam.items]
    cache = {}

    def dz(Z):
        if Z not in cache:
            cache[Z] = det_cols([phi[z] for z in elems(Z)], n)
        return cache[Z]
    Mx = [[0] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            if S[i] & C[j]:
                continue
            s = 0
            for P, l in lam.items():
                if P & (S[i] | C[j]):
                    continue
                s ^= mul(l, dz(S[i] | C[j] | P))
            Mx[i][j] = s
    return Mx


def c1_arcs(fam):
    S = [A & ~B for A, B in fam.items]
    C = [B & ~A for A, B in fam.items]
    Ts = fam.Tset()
    m = fam.m
    arcs = set()
    for i in range(m):
        for j in range(m):
            if i != j and not (S[i] & C[j]) and any(not (P & (S[i] | C[j])) for P in Ts):
                arcs.add((i, j))
    return arcs


def acyclic(m, arcs):
    adj = {i: [] for i in range(m)}
    for i, j in arcs:
        adj[i].append(j)
    col = [0] * m

    def dfs(u):
        col[u] = 1
        for v in adj[u]:
            if col[v] == 1:
                return False
            if col[v] == 0 and not dfs(v):
                return False
        col[u] = 2
        return True
    return all(col[u] or dfs(u) for u in range(m))


# ---------- Theorem O' / O3 ----------
class KCtx:
    """phi|_K = identity (coordinate = position in sorted K), psi generic outside K; F supported on T_K."""

    def __init__(self, fam, a, b, K, rng, N):
        self.fam, self.a, self.b = fam, a, b
        self.n = a + b - 2
        self.K = K
        self.Kl = elems(K)
        assert len(self.Kl) == self.n
        idx = {p: t for t, p in enumerate(self.Kl)}
        phi = {}
        for x in range(N):
            if x in idx:
                v = [0] * self.n
                v[idx[x]] = 1
                phi[x] = v
            else:
                phi[x] = [rgf.rnd(rng) for _ in range(self.n)]
        self.idx = idx
        self.ctx = Ctx(fam, a, b, phi)
        self.TK = sorted(t for t in fam.Tset() if t & ~K == 0)
        self.UK = 0
        for t in self.TK:
            self.UK |= t
        self.classes = [tuple(sorted(idx[p] for p in elems(t))) for t in self.TK]

    def class_coeffs(self, i, j):
        """{class index: coefficient at this psi} with N_ij = sum_c lambda_c coef_c."""
        out = {}
        phi = self.ctx.phi
        for (u, v), d in self.ctx.meet_terms(i, j):
            x, y = phi[u], phi[v]
            for ci, (r, s) in enumerate(self.classes):
                t = mul(x[r], y[s]) ^ mul(x[s], y[r])
                if t:
                    out[ci] = out.get(ci, 0) ^ mul(t, d)
        return {c: v for c, v in out.items() if v}

    def arcs(self):
        m = self.fam.m
        arcs = set()
        for i in range(m):
            A = self.fam.items[i][0]
            for j in range(m):
                if i == j:
                    continue
                X = A & self.fam.items[j][1]
                if pc(X) <= 2 and (X & ~self.K):
                    arcs.add((i, j))
        return arcs

    def cond_a(self):
        for A, B in self.fam.items:
            T = A & B
            if T & ~self.K == 0:
                continue
            inter = T & self.K
            if inter == 0:
                if not self.TK:
                    return False
            elif not (inter & self.UK):
                return False
        return True

    def L(self, i, j):
        """class sets L_ij of Theorem O3 (as written in the notes)."""
        A = self.fam.items[i][0]
        B = self.fam.items[j][1]
        K = self.K
        if i == j:
            T = A & B
            if T & ~K == 0:
                return {self.TK.index(T)}
            inter = T & K
            if inter == 0:
                return set(range(len(self.TK)))
            return {c for c, t in enumerate(self.TK) if t & inter}
        X = A & B
        out = set()
        if pc(X) > 2:
            return out
        for Q in combinations(elems(A), 2):
            qm = rfam.bits(Q)
            if X & ~qm or qm & ~K == 0:
                continue
            inter = qm & K
            if inter == 0:
                out |= set(range(len(self.TK)))
            else:
                out |= {c for c, t in enumerate(self.TK) if t & inter}
        return out


def lin(d, lam):
    s = 0
    for c, v in d.items():
        s ^= mul(v, lam[c])
    return s


# ---------- Theorem U construction ----------
def symplectic_psi(G, N):
    """G alternating NxN. Return (Psi, s) with Psi (2s x N), Psi^T J Psi = G, J = s blocks [[0,1],[1,0]]."""
    def form(x, y):
        s = 0
        for p in range(N):
            if x[p]:
                gp = G[p]
                for q in range(N):
                    if y[q] and gp[q]:
                        s ^= mul(mul(x[p], gp[q]), y[q])
        return s
    vecs = [[1 if r == c else 0 for r in range(N)] for c in range(N)]
    pairs, zeros = [], []
    while vecs:
        u = vecs.pop(0)
        partner = next((t for t, v in enumerate(vecs) if form(u, v)), None)
        if partner is None:
            zeros.append(u)
            continue
        v = vecs.pop(partner)
        ic = rgf.inv(form(u, v))
        v = [mul(ic, x) for x in v]
        new = []
        for w in vecs:
            a1, a2 = form(w, v), form(w, u)
            new.append([w[p] ^ mul(a1, u[p]) ^ mul(a2, v[p]) for p in range(N)])
        vecs = new
        pairs.append((u, v))
    cols = []
    for u, v in pairs:
        cols += [u, v]
    cols += zeros
    P = [[cols[c][r] for c in range(N)] for r in range(N)]
    Pinv = rgf.matinv(P)
    return Pinv[:2 * len(pairs)], len(pairs)
