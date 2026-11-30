"""Referee round 3: independent library.

Own GF(2^16) arithmetic (numpy, log tables), own family structure, own literal validity test,
own literal meet matrix (CALBET.md (G3)):
    M_ij = sum_{Q subset A_i, |Q| = 2} F(phi Q) * det phi((A_i \\ Q) u B_j)     (char 2, no signs)
where a determinant with a repeated column is 0.  Nothing here imports agents' code; only their
data files are read.  Paths are handled relative to this file."""
import os, json, glob, random
from itertools import combinations
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CAL = os.path.normpath(os.path.join(HERE, ".."))

# ---------------------------------------------------------------- GF(2^16)
POLY = 0x1100B          # x^16 + x^12 + x^3 + x + 1
Q1 = 65535
EXP = np.zeros(2 * Q1 + 2, dtype=np.int64)
LOG = np.zeros(65536, dtype=np.int64)
_x = 1
for _k in range(Q1):
    EXP[_k] = _x
    LOG[_x] = _k
    _x <<= 1
    if _x & 0x10000:
        _x ^= POLY
assert _x == 1
EXP[Q1:2 * Q1] = EXP[:Q1]
assert len(set(EXP[:Q1].tolist())) == Q1, "polynomial not primitive"


def mul(a, b):
    a = np.asarray(a, dtype=np.int64); b = np.asarray(b, dtype=np.int64)
    r = EXP[LOG[a] + LOG[b]]
    return np.where((a == 0) | (b == 0), 0, r)


def smul(a, b):
    if a == 0 or b == 0:
        return 0
    return int(EXP[LOG[a] + LOG[b]])


def inv(a):
    assert a != 0
    return int(EXP[(Q1 - LOG[a]) % Q1])


def rnd(rng):
    return rng.randrange(1, 65536)


def matmul(A, B):
    A = np.asarray(A, dtype=np.int64); B = np.asarray(B, dtype=np.int64)
    C = np.zeros((A.shape[0], B.shape[1]), dtype=np.int64)
    for k in range(A.shape[1]):
        C ^= mul(A[:, k][:, None], B[k, :][None, :])
    return C


def det(M):
    M = np.array(M, dtype=np.int64)
    n = M.shape[0]
    d = 1
    for c in range(n):
        nz = np.nonzero(M[c:, c])[0]
        if len(nz) == 0:
            return 0
        r = c + nz[0]
        if r != c:
            M[[c, r]] = M[[r, c]]
        piv = int(M[c, c]); d = smul(d, piv)
        ip = inv(piv)
        rows = c + 1 + np.nonzero(M[c + 1:, c])[0]
        if len(rows):
            fac = mul(M[rows, c], ip)
            M[rows] ^= mul(fac[:, None], M[c][None, :])
    return d


def rank(M):
    M = np.array(M, dtype=np.int64)
    if M.size == 0:
        return 0
    rws, cls = M.shape
    r = 0
    for c in range(cls):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0:
            continue
        p = r + nz[0]
        if p != r:
            M[[r, p]] = M[[p, r]]
        ip = inv(int(M[r, c]))
        rows = np.nonzero(M[:, c])[0]
        rows = rows[rows != r]
        if len(rows):
            fac = mul(M[rows, c], ip)
            M[rows] ^= mul(fac[:, None], M[r][None, :])
        r += 1
        if r == rws:
            break
    return r


def matinv(M):
    M = np.array(M, dtype=np.int64); n = M.shape[0]
    A = np.concatenate([M, np.eye(n, dtype=np.int64)], axis=1)
    for c in range(n):
        nz = np.nonzero(A[c:, c])[0]
        if len(nz) == 0:
            return None
        p = c + nz[0]
        if p != c:
            A[[c, p]] = A[[p, c]]
        A[c] = mul(A[c], inv(int(A[c, c])))
        rows = np.nonzero(A[:, c])[0]
        rows = rows[rows != c]
        if len(rows):
            A[rows] ^= mul(A[rows, c][:, None], A[c][None, :])
    return A[:, n:]


# ---------------------------------------------------------------- sets / families
def pc(x):
    return bin(x).count("1")


def el(x):
    out = []; i = 0
    while x:
        if x & 1:
            out.append(i)
        x >>= 1; i += 1
    return out


def bm(it):
    s = 0
    for p in it:
        s |= 1 << p
    return s


def C(n, k):
    if k < 0 or n < 0 or k > n:
        return 0
    from math import comb
    return comb(n, k)


def f_ab(a, b):
    if a > b:
        a, b = b, a
    return sum(2 ** (c - 2) * C(a + b - 2 * c, a - c) for c in range(2, a + 1))


def norm(items):
    """items: list of (A, B) masks.  Relabel to 0..N-1, transpose to a <= b."""
    X = 0
    for A, B in items:
        X |= A | B
    pts = el(X); mp = {p: t for t, p in enumerate(pts)}
    rl = lambda S: bm(mp[p] for p in el(S))
    items = [(rl(A), rl(B)) for A, B in items]
    a, b = pc(items[0][0]), pc(items[0][1])
    if a > b:
        items = [(B, A) for A, B in items]
    return items


def valid_literal(items):
    """Literal Calbet condition: sizes constant, |A_i & B_i| = 2, and for all i != j and ALL k,
    A_i & B_j is not a subset of T_k."""
    a, b = pc(items[0][0]), pc(items[0][1])
    T = []
    for A, B in items:
        if pc(A) != a or pc(B) != b or pc(A & B) != 2:
            return False
        T.append(A & B)
    for i, (Ai, _) in enumerate(items):
        for j, (_, Bj) in enumerate(items):
            if i == j:
                continue
            W = Ai & Bj
            for Tk in T:
                if W & ~Tk == 0:
                    return False
    return True


class Fam:
    def __init__(self, items):
        self.items = items
        self.m = len(items)
        X = U = 0
        for A, B in items:
            X |= A | B; U |= A & B
        self.X, self.U = X, U
        self.N = pc(X)
        self.a, self.b = pc(items[0][0]), pc(items[0][1])
        self.n = self.a + self.b - 2
        self.T = [A & B for A, B in items]
        self.Tset = sorted(set(self.T))
        self.np1UX = (self.N == self.n + 1 and U == X)
        if self.N == self.n + 1:
            self.r = [el(X & ~(A | B))[0] for A, B in items]
        # arcs (pair intersections), label -> arcs
        self.arcs = {}
        self.big = 0
        for i, (Ai, _) in enumerate(items):
            for j, (_, Bj) in enumerate(items):
                if i == j:
                    continue
                W = Ai & Bj
                if pc(W) == 2:
                    rr = el(X & ~(Ai | Bj)) if self.N == self.n + 1 else None
                    self.arcs[(i, j)] = (W, rr[0] if rr else None)
        self.lab = {}
        for (i, j), (W, r) in self.arcs.items():
            self.lab.setdefault(W, []).append((i, j))

    # T-graph
    def tadj(self):
        adj = {u: set() for u in el(self.X)}
        for P in self.Tset:
            u, w = el(P); adj[u].add(w); adj[w].add(u)
        return adj

    def is_pm(self):
        return self.U == self.X and all(len(s) == 1 for s in self.tadj().values())


def components(vertices, edges):
    """edges: iterable of (u, w).  Returns list of sets."""
    par = {v: v for v in vertices}
    def fd(v):
        while par[v] != v:
            par[v] = par[par[v]]; v = par[v]
        return v
    for u, w in edges:
        a, b = fd(u), fd(w)
        if a != b:
            par[a] = b
    comp = {}
    for v in vertices:
        comp.setdefault(fd(v), set()).add(v)
    return list(comp.values())


def acyclic(m, arcs):
    adj = [[] for _ in range(m)]; indeg = [0] * m
    for i, j in arcs:
        adj[i].append(j); indeg[j] += 1
    st = [i for i in range(m) if indeg[i] == 0]; order = []
    while st:
        u = st.pop(); order.append(u)
        for w in adj[u]:
            indeg[w] -= 1
            if indeg[w] == 0:
                st.append(w)
    return order if len(order) == m else None


# ---------------------------------------------------------------- meet matrix
def phiF_from_Gv(G, v, rng):
    """Own construction of (phi, F) with phi: K^N -> K^n surjective, ker phi = <v>,
    phi^T F phi = G.  Requires G alternating, G v = 0, v != 0.  A random change of basis R is
    applied so that phi is not in a special position."""
    N = len(v); n = N - 1
    u0 = next(u for u in range(N) if v[u] != 0)
    others = [u for u in range(N) if u != u0]
    P = np.zeros((n, N), dtype=np.int64)
    iv0 = inv(int(v[u0]))
    for t, u in enumerate(others):
        P[t, u] = 1
        P[t, u0] = smul(int(v[u]), iv0)
    F0 = np.array(G, dtype=np.int64)[np.ix_(others, others)]
    while True:
        R = np.array([[rnd(rng) for _ in range(n)] for _ in range(n)], dtype=np.int64)
        Ri = matinv(R)
        if Ri is not None:
            break
    phi = matmul(R, P)
    F = matmul(matmul(Ri.T.copy(), F0), Ri)
    # checks
    assert not np.any(matmul(phi, np.array(v, dtype=np.int64)[:, None])), "phi v != 0"
    assert rank(phi) == n
    assert np.array_equal(matmul(matmul(phi.T.copy(), F), phi), np.array(G, dtype=np.int64)), "phi^T F phi != G"
    assert not np.any(np.diag(F)) and np.array_equal(F, F.T)
    return phi, F


def meet_literal(fam, phi, F):
    """Literal (G3) meet matrix."""
    items = fam.items
    Gp = matmul(matmul(phi.T.copy(), F), phi)     # Gp[u,w] = F(phi u, phi w)
    cache = {}
    def dt(S):
        if S not in cache:
            cache[S] = det(phi[:, el(S)])
        return cache[S]
    m = fam.m
    M = np.zeros((m, m), dtype=np.int64)
    pairs = []
    for Ai, _ in items:
        pairs.append([(Q, Ai & ~Q) for Q in (bm(q) for q in combinations(el(Ai), 2))])
    for i in range(m):
        for j, (_, Bj) in enumerate(items):
            s = 0
            for Q, rest in pairs[i]:
                if rest & Bj:
                    continue                    # repeated column => det = 0
                u, w = el(Q)
                g = int(Gp[u, w])
                if g:
                    s ^= smul(g, dt(rest | Bj))
            M[i, j] = s
    return M


def generic_phiF(N, n, rng):
    phi = np.array([[rnd(rng) for _ in range(N)] for _ in range(n)], dtype=np.int64)
    F = np.zeros((n, n), dtype=np.int64)
    for p, q in combinations(range(n), 2):
        F[p, q] = F[q, p] = rnd(rng)
    return phi, F


# ---------------------------------------------------------------- loaders (agents' data files only)
def _fam_from(raw):
    out = []
    for A, B in raw:
        out.append((A if isinstance(A, int) else bm(A), B if isinstance(B, int) else bm(B)))
    return out


def load_jsonl(path, key="family", limit=None):
    out = []
    with open(path) as fh:
        for t, l in enumerate(fh):
            if limit is not None and t >= limit:
                break
            r = json.loads(l)
            if key in r and r[key]:
                out.append((f"{os.path.relpath(path, CAL)}#{t}".replace("\\", "/"), _fam_from(r[key])))
    return out


def load(which, limit=None):
    """Named data sets.  Returns [(name, items normalised)]."""
    raw = []
    if which in ("np1", "pm"):
        for p in sorted(glob.glob(os.path.join(CAL, "d", "logs", which + "_*.jsonl"))):
            raw += load_jsonl(p, limit=limit)
    elif which == "fcores":
        p = os.path.join(CAL, "f", "logs", "reduce_np1pm_full.jsonl")
        with open(p) as fh:
            for l in fh:
                r = json.loads(l)
                for t, c in enumerate(r.get("cores", [])):
                    raw.append((f"{r['name']}/core{t}", _fam_from(c["items"])))
                if limit is not None and len(raw) >= limit:
                    break
    elif which == "cex":
        d = json.load(open(os.path.join(CAL, "d", "data", "n1_counterexamples.json")))
        raw = [(f"n1cex#{t}", _fam_from(r["family"])) for t, r in enumerate(d["families"])]
    elif which == "pmnodisj":
        d = json.load(open(os.path.join(CAL, "e", "data", "pm_no_disjoint_mu.json")))
        raw = [("pm_no_disjoint_mu", _fam_from(d["family"]))]
    elif which.startswith("adv_") or which == "sat":
        raw = load_jsonl(os.path.join(CAL, "g", "data", which + ".jsonl"), limit=limit)
    elif which == "hcores":
        raw = load_jsonl(os.path.join(CAL, "h", "data", "cores_excess.jsonl"), key="items", limit=limit)
    return [(nm, norm(it)) for nm, it in raw if it]


def relname(p):
    return os.path.relpath(p, CAL).replace("\\", "/")


def nullspace(M):
    """basis of {x : M x = 0} (rows)."""
    M = np.array(M, dtype=np.int64)
    rws, cls = M.shape
    piv = []; r = 0
    for c in range(cls):
        if r == rws:
            break
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0:
            continue
        p = r + nz[0]
        if p != r:
            M[[r, p]] = M[[p, r]]
        M[r] = mul(M[r], inv(int(M[r, c])))
        rows = np.nonzero(M[:, c])[0]; rows = rows[rows != r]
        if len(rows):
            M[rows] ^= mul(M[rows, c][:, None], M[r][None, :])
        piv.append(c); r += 1
    free = [c for c in range(cls) if c not in piv]
    out = []
    for fcol in free:
        x = np.zeros(cls, dtype=np.int64); x[fcol] = 1
        for t, c in enumerate(piv):
            x[c] = M[t, fcol]
        out.append(x)
    return np.array(out, dtype=np.int64).reshape(len(out), cls)


def formula_M(fam, G, v):
    """Agent G's Lemma 1 formula: M_ij = G(W_ij) v(r_ij) on arcs, G(T_i) v(r_i) on the diagonal, 0 else."""
    m = fam.m
    M = np.zeros((m, m), dtype=np.int64)
    for i in range(m):
        u, w = el(fam.T[i]); M[i, i] = smul(int(G[u, w]), int(v[fam.r[i]]))
    for (i, j), (W, r) in fam.arcs.items():
        u, w = el(W); M[i, j] = smul(int(G[u, w]), int(v[r]))
    return M
