"""Referee round 4: independent library (pure Python).

Own GF(2^16) arithmetic with a modulus different from round 3 (x^16+x^5+x^3+x^2+1, primitivity
checked at import), own literal validity test (all k), own literal (G3) meet matrix

    M_ij = sum_{Q subset A_i, |Q|=2} F(phi Q) * det phi((A_i \\ Q) u B_j)      (char 2, no signs)

(a repeated column gives 0), own loaders for the agents' DATA files only.  No agents' code and no
earlier referee code is imported.  Paths are relative to this file.
"""
import os, json, random
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
CAL = os.path.normpath(os.path.join(HERE, ".."))

# ------------------------------------------------------------------ GF(2^16)
POLY = 0x1002D            # x^16 + x^5 + x^3 + x^2 + 1
QM = 65535
EXP = [0] * (2 * QM + 2)
LOG = [0] * 65536
_x = 1
for _k in range(QM):
    EXP[_k] = _x
    LOG[_x] = _k
    _x <<= 1
    if _x & 0x10000:
        _x ^= POLY
assert _x == 1
for _k in range(QM, 2 * QM + 2):
    EXP[_k] = EXP[_k - QM]
assert len(set(EXP[:QM])) == QM, "modulus not primitive"


def mul(a, b):
    if a == 0 or b == 0:
        return 0
    return EXP[LOG[a] + LOG[b]]


def inv(a):
    assert a
    return EXP[(QM - LOG[a]) % QM]


def rnd(rng):
    return rng.randrange(1, 65536)


def det(Min):
    M = [list(r) for r in Min]
    n = len(M)
    d = 1
    for c in range(n):
        p = None
        for r in range(c, n):
            if M[r][c]:
                p = r
                break
        if p is None:
            return 0
        if p != c:
            M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        d = mul(d, pv)
        ip = inv(pv)
        rowc = M[c]
        for r in range(c + 1, n):
            v = M[r][c]
            if v:
                f = mul(v, ip)
                lf = LOG[f]
                rr = M[r]
                for k in range(c, n):
                    if rowc[k]:
                        rr[k] ^= EXP[lf + LOG[rowc[k]]]
    return d


def rank(Min):
    M = [list(r) for r in Min]
    if not M:
        return 0
    nr, nc = len(M), len(M[0])
    rk = 0
    for c in range(nc):
        p = None
        for r in range(rk, nr):
            if M[r][c]:
                p = r
                break
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        ip = inv(M[rk][c])
        for r in range(nr):
            if r != rk and M[r][c]:
                f = mul(M[r][c], ip)
                for k in range(c, nc):
                    if M[rk][k]:
                        M[r][k] ^= mul(f, M[rk][k])
        rk += 1
        if rk == nr:
            break
    return rk


def nullspace(Min, ncols):
    """basis of {x : M x = 0}"""
    M = [list(r) for r in Min]
    nr = len(M)
    piv = []
    rk = 0
    for c in range(ncols):
        p = None
        for r in range(rk, nr):
            if M[r][c]:
                p = r
                break
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        ip = inv(M[rk][c])
        M[rk] = [mul(ip, v) for v in M[rk]]
        for r in range(nr):
            if r != rk and M[r][c]:
                f = M[r][c]
                M[r] = [M[r][k] ^ mul(f, M[rk][k]) for k in range(ncols)]
        piv.append(c)
        rk += 1
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for fc in free:
        x = [0] * ncols
        x[fc] = 1
        for i, pc in enumerate(piv):
            x[pc] = M[i][fc]
        basis.append(x)
    return basis


# ------------------------------------------------------------------ combinatorics
def binom(n, k):
    if k < 0 or k > n or n < 0:
        return 0
    from math import comb
    return comb(n, k)


def f_ab(a, b):
    a, b = min(a, b), max(a, b)
    return sum(2 ** (c - 2) * binom(a + b - 2 * c, a - c) for c in range(2, a + 1))


class Fam:
    def __init__(self, items, name=""):
        self.items = [(frozenset(A), frozenset(B)) for A, B in items]
        self.name = name
        self.m = len(self.items)
        self.a = len(self.items[0][0])
        self.b = len(self.items[0][1])
        self.n = self.a + self.b - 2
        pts = set()
        for A, B in self.items:
            pts |= A | B
        self.X = sorted(pts)
        self.N = len(self.X)
        self.T = [A & B for A, B in self.items]
        self.S = [A - B for A, B in self.items]
        self.C = [B - A for A, B in self.items]
        self.Y = [A | B for A, B in self.items]
        self.Tset = set(self.T)
        self.U = set()
        for t in self.T:
            self.U |= t
        self.R = [frozenset(self.X) - y for y in self.Y]

    def W(self, i, j):
        return self.items[i][0] & self.items[j][1]

    def bad_label(self, W):
        return len(W) == 0 or (len(W) == 1 and W <= self.U) or W in self.Tset


def valid(fam, groundN=None):
    """literal: sizes, |A_i & B_i| = 2, and A_i & B_j not subset of any A_k & B_k (all k)"""
    it = fam.items
    for A, B in it:
        if len(A) != fam.a or len(B) != fam.b or len(A & B) != 2:
            return False
    if len(set(it)) != len(it):
        return False
    Ts = [A & B for A, B in it]
    for i in range(len(it)):
        for j in range(len(it)):
            if i == j:
                continue
            W = it[i][0] & it[j][1]
            for t in Ts:
                if W <= t:
                    return False
    return True


# ------------------------------------------------------------------ meet matrix (G3)
def meet_literal(fam, phi, F):
    """phi: dict point -> vector (list, length n); F: n x n alternating matrix (list of lists).
    returns literal (G3) matrix."""
    n = fam.n
    dcache = {}

    def dt(Z):
        key = frozenset(Z)
        if key not in dcache:
            cols = sorted(key)
            dcache[key] = det([[phi[c][r] for c in cols] for r in range(n)])
        return dcache[key]

    def Fv(u, w):
        pu, pw = phi[u], phi[w]
        s = 0
        for r in range(n):
            if pu[r]:
                t = 0
                Fr = F[r]
                for c in range(n):
                    if Fr[c] and pw[c]:
                        t ^= mul(Fr[c], pw[c])
                if t:
                    s ^= mul(pu[r], t)
        return s

    Fcache = {}

    def Fq(Q):
        if Q not in Fcache:
            u, w = sorted(Q)
            Fcache[Q] = Fv(u, w)
        return Fcache[Q]

    m = fam.m
    M = [[0] * m for _ in range(m)]
    for i in range(m):
        A = fam.items[i][0]
        pairs = [frozenset(q) for q in combinations(sorted(A), 2)]
        for j in range(m):
            B = fam.items[j][1]
            s = 0
            for Q in pairs:
                rest = A - Q
                if rest & B:
                    continue
                fq = Fq(Q)
                if fq == 0:
                    continue
                d = dt(rest | B)
                if d:
                    s ^= mul(fq, d)
            M[i][j] = s
    return M


def generic_phiF(fam, rng):
    n = fam.n
    phi = {p: [rnd(rng) for _ in range(n)] for p in fam.X}
    F = alt_random(n, rng)
    return phi, F


def alt_random(n, rng):
    F = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            F[i][j] = F[j][i] = rnd(rng)
    return F


def NK_point(fam, K, rng, g=None, p=None):
    """phi = id on K (coordinate order = sorted K), phi(z) = p_z for z not in K,
    F = sum_{P in T_K} g_P e_P^*.  Returns (phi, F, g, p)."""
    K = sorted(K)
    idx = {k: r for r, k in enumerate(K)}
    n = fam.n
    assert len(K) == n
    phi = {}
    for k in K:
        v = [0] * n
        v[idx[k]] = 1
        phi[k] = v
    if p is None:
        p = {z: [rnd(rng) for _ in range(n)] for z in fam.X if z not in idx}
    for z in fam.X:
        if z not in idx:
            phi[z] = list(p[z]) if isinstance(p[z], list) else [p[z].get(k, 0) for k in K]
    TK = [P for P in fam.Tset if P <= set(K)]
    if g is None:
        g = {P: rnd(rng) for P in TK}
    F = [[0] * n for _ in range(n)]
    for P in TK:
        u, w = sorted(P)
        F[idx[u]][idx[w]] ^= g.get(P, 0)
        F[idx[w]][idx[u]] ^= g.get(P, 0)
    return phi, F, g, p


# ------------------------------------------------------------------ graphs
def sccs(nodes, arcs):
    """Tarjan; arcs: dict node -> iterable of successors"""
    index = {}
    low = {}
    st = []
    on = set()
    out = []
    cnt = [0]
    import sys
    sys.setrecursionlimit(10000)

    def sc(v):
        index[v] = low[v] = cnt[0]
        cnt[0] += 1
        st.append(v)
        on.add(v)
        for w in arcs.get(v, ()):
            if w not in index:
                sc(w)
                low[v] = min(low[v], low[w])
            elif w in on:
                low[v] = min(low[v], index[w])
        if low[v] == index[v]:
            comp = []
            while True:
                w = st.pop()
                on.discard(w)
                comp.append(w)
                if w == v:
                    break
            out.append(sorted(comp))

    for v in nodes:
        if v not in index:
            sc(v)
    return out


def acyclic(nodes, arcs):
    return all(len(c) == 1 and c[0] not in set(arcs.get(c[0], ())) for c in sccs(nodes, arcs))


# ------------------------------------------------------------------ loaders (data files only)
def _items(raw):
    return [(list(A), list(B)) for A, B in raw]


def load_jsonl(rel, key="items", limit=None):
    path = os.path.join(CAL, rel)
    out = []
    with open(path) as fh:
        for ln, line in enumerate(fh):
            if limit is not None and ln >= limit:
                break
            d = json.loads(line)
            raw = d.get(key) or d.get("family") or d.get("items")
            out.append((d.get("name", "%s#%d" % (rel, ln)), Fam(_items(raw), d.get("name", ""))))
    return out


def load_cores():
    """the 248 excess-core entries: H's 171 stored, 44 + 30 generated, 3 survivors"""
    out = []
    for rel, tag in (("h/data/cores_excess.jsonl", "st"), ("h/data/gen_cores_run1.jsonl", "g1"),
                     ("h/data/gen_cores_run2.jsonl", "g2"), ("h/data/survivors.jsonl", "sv")):
        for k, (nm, fam) in enumerate(load_jsonl(rel)):
            out.append(("%s#%d" % (tag, k), nm, fam))
    return out


def canon(fam):
    return tuple(sorted((tuple(sorted(A)), tuple(sorted(B))) for A, B in fam.items))
