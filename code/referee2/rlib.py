"""Referee-2 core library: families, validity, exterior algebra over GF(2^16), meet matrix,
c-vectors, symplectic factorisation, loaders. Independent of the agents' code; only their
data files are read."""
import itertools, json, os, random
from functools import lru_cache
from math import comb
import numpy as np
import gf

HERE = os.path.dirname(os.path.abspath(__file__))
CB = os.path.dirname(HERE)  # compute/calbet


# ---------------------------------------------------------------- numbers
def f_ab(a, b):
    return sum(2 ** (c - 2) * comb(a + b - 2 * c, a - c) for c in range(2, a + 1))


def g_nk(n, k):
    return sum((-1) ** j * comb(n, k - 2 * j) for j in range(0, k // 2 + 1))


# ---------------------------------------------------------------- families
class Fam:
    def __init__(self, items, a=None, b=None):
        self.A = [frozenset(x[0]) for x in items]
        self.B = [frozenset(x[1]) for x in items]
        self.m = len(items)
        self.a = a if a is not None else (len(self.A[0]) if items else 0)
        self.b = b if b is not None else (len(self.B[0]) if items else 0)
        self.T = [self.A[i] & self.B[i] for i in range(self.m)]
        self.S = [self.A[i] - self.T[i] for i in range(self.m)]
        self.C = [self.B[i] - self.T[i] for i in range(self.m)]
        self.Y = [self.A[i] | self.B[i] for i in range(self.m)]
        self.X = sorted(set().union(*self.Y)) if items else []
        self.U = set().union(*self.T) if items else set()
        self.Tset = set(self.T)
        self.n = self.a + self.b - 2

    def items(self):
        return [(sorted(self.A[i]), sorted(self.B[i])) for i in range(self.m)]

    def W(self, i, j):
        return self.A[i] & self.B[j]


def valid_literal(F):
    """literal check: sizes, |A_i cap B_i|=2, and A_i cap B_j not subset of T_k for all i!=j, all k."""
    for i in range(F.m):
        if len(F.A[i]) != F.a or len(F.B[i]) != F.b or len(F.T[i]) != 2:
            return False
    for i in range(F.m):
        for j in range(F.m):
            if i == j:
                continue
            W = F.A[i] & F.B[j]
            for k in range(F.m):
                if W <= F.T[k]:
                    return False
    return True


def arcs(F):
    """ordered pairs (i,j), i!=j, |A_i cap B_j| <= 2."""
    return [(i, j) for i in range(F.m) for j in range(F.m) if i != j and len(F.A[i] & F.B[j]) <= 2]


# ---------------------------------------------------------------- exterior algebra
@lru_cache(None)
def combos(n, k):
    L = list(itertools.combinations(range(n), k))
    return L, {c: t for t, c in enumerate(L)}


@lru_cache(None)
def wedge_tables(n, k):
    """for Lambda^k -> Lambda^{k+1} by wedge with v: new[S] = sum_{p in S} old[S-p] v[p]."""
    Lk1, _ = combos(n, k + 1)
    _, ik = combos(n, k)
    idx = np.zeros((len(Lk1), k + 1), dtype=np.int64)
    pts = np.zeros((len(Lk1), k + 1), dtype=np.int64)
    for s, S in enumerate(Lk1):
        for t, p in enumerate(S):
            idx[s, t] = ik[S[:t] + S[t + 1:]]
            pts[s, t] = p
    return idx, pts


def wedge_many(vecs, n):
    """vecs: list of length-n numpy arrays; returns coordinates of v1 ^ ... ^ vk in Lambda^k (char 2)."""
    cur = np.array([1], dtype=np.int64)
    for k, v in enumerate(vecs):
        idx, pts = wedge_tables(n, k)
        new = np.zeros(idx.shape[0], dtype=np.int64)
        for t in range(k + 1):
            new ^= gf.emul(cur[idx[:, t]], np.asarray(v)[pts[:, t]])
        cur = new
    return cur


@lru_cache(None)
def contract_tables(n, a):
    """iota_F : Lambda^a -> Lambda^{a-2}: c[R] = sum_{p<q not in R} F_pq w[R+{p,q}]."""
    La2, _ = combos(n, a - 2)
    _, ia = combos(n, a)
    rows = []
    for R in La2:
        rest = [x for x in range(n) if x not in R]
        lst = []
        for p, q in itertools.combinations(rest, 2):
            S = tuple(sorted(R + (p, q)))
            lst.append((ia[S], p, q))
        rows.append(lst)
    L = len(rows[0]) if rows else 0
    I = np.array([[x[0] for x in r] for r in rows], dtype=np.int64).reshape(len(rows), L)
    P = np.array([[x[1] for x in r] for r in rows], dtype=np.int64).reshape(len(rows), L)
    Qq = np.array([[x[2] for x in r] for r in rows], dtype=np.int64).reshape(len(rows), L)
    return I, P, Qq


def contract(w, Fm, n, a):
    I, P, Qq = contract_tables(n, a)
    Fv = Fm[P, Qq]
    out = np.zeros(I.shape[0], dtype=np.int64)
    for t in range(I.shape[1]):
        out ^= gf.emul(w[I[:, t]], Fv[:, t])
    return out


@lru_cache(None)
def comp_index(n, k):
    """for Lambda^k index s, the index in Lambda^{n-k} of the complement."""
    Lk, _ = combos(n, k)
    _, ic = combos(n, n - k)
    return np.array([ic[tuple(x for x in range(n) if x not in S)] for S in Lk], dtype=np.int64)


def pair(c, beta, n, k):
    """c in Lambda^k, beta in Lambda^{n-k}; c ^ beta in Lambda^n (char 2)."""
    ci = comp_index(n, k)
    v = gf.emul(c, beta[ci])
    return int(np.bitwise_xor.reduce(v)) if len(v) else 0


def alt_rand(n, rng=random, support=None):
    """random alternating n x n matrix (symmetric, zero diagonal, char 2); optional support set of pairs."""
    Fm = np.zeros((n, n), dtype=np.int64)
    for p in range(n):
        for q in range(p + 1, n):
            if support is None or (p, q) in support:
                v = rng.randrange(1, gf.Q)
                Fm[p, q] = Fm[q, p] = v
    return Fm


def form(Fm, u, v):
    """u^T F v."""
    return int(np.bitwise_xor.reduce(gf.emul(u, gf.matmul(Fm, np.asarray(v).reshape(-1, 1)).ravel())))


def cvecs(Alist, phi, Fm, n):
    """c_i = iota_F phi(A_i) in Lambda^{a-2}. phi: dict point -> vector (len n). Alist: list of sets (any sizes)."""
    out = []
    for A in Alist:
        a = len(A)
        w = wedge_many([phi[x] for x in sorted(A)], n)
        out.append(contract(w, Fm, n, a) if a >= 2 else None)
    return out


def meet_matrix(F, phi, Fm, n=None, rowsA=None, colsB=None):
    """M_ij = c_i ^ phi(B_j) (char-2 meet form)."""
    n = n if n is not None else F.n
    A = rowsA if rowsA is not None else F.A
    B = colsB if colsB is not None else F.B
    a = len(next(iter(A)))
    C = cvecs(A, phi, Fm, n)
    Bw = [wedge_many([phi[x] for x in sorted(Bj)], n) for Bj in B]
    ci = comp_index(n, a - 2)
    Cm = np.array(C, dtype=np.int64)
    Bm = np.array([bw[ci] for bw in Bw], dtype=np.int64)
    return gf.matmul(Cm, Bm.T)


def meet_literal(F, phi, Fm, n=None):
    """M_ij = sum_{Q subset A_i, |Q|=2} F(phi Q) det phi((A_i\\Q) cup B_j), literal; sets with repeated points give 0."""
    n = n if n is not None else F.n
    M = np.zeros((F.m, F.m), dtype=np.int64)
    for i in range(F.m):
        for j in range(F.m):
            s = 0
            for Qp in itertools.combinations(sorted(F.A[i]), 2):
                rest = (F.A[i] - set(Qp))
                if rest & F.B[j]:
                    cols = [phi[x] for x in sorted(rest)] + [phi[x] for x in sorted(F.B[j])]
                    # repeated vector -> det 0 (still compute literally with duplicates)
                    cols = [phi[x] for x in sorted(rest)] + [phi[x] for x in sorted(F.B[j])]
                else:
                    cols = [phi[x] for x in sorted(rest)] + [phi[x] for x in sorted(F.B[j])]
                fq = form(Fm, phi[Qp[0]], phi[Qp[1]])
                if fq == 0:
                    continue
                d = gf.det(np.array(cols, dtype=np.int64).T)
                s ^= gf.mul(fq, d)
            M[i, j] = s
    return M


def generic_phi(points, n, rng=random):
    return {x: gf.rndvec(n, rng) for x in points}


# ---------------------------------------------------------------- symplectic factorisation
def symplectic_factor(G):
    """G alternating (char 2) N x N. Returns Psi (r x N) with Psi^T J Psi = G, J = blocks [[0,1],[1,0]]."""
    G = np.asarray(G, dtype=np.int64)
    N = G.shape[0]

    def B(x, y):
        return int(np.bitwise_xor.reduce(gf.emul(x, gf.matmul(G, y.reshape(-1, 1)).ravel())))

    R = [np.eye(N, dtype=np.int64)[k] for k in range(N)]
    basis = []
    while True:
        found = None
        for s in range(len(R)):
            for t in range(s + 1, len(R)):
                v = B(R[s], R[t])
                if v:
                    found = (s, t, v)
                    break
            if found:
                break
        if not found:
            break
        s, t, v = found
        p = R[s].copy()
        q = gf.vmul(R[t], gf.inv(v))
        basis.append((p, q))
        newR = []
        for r in R:
            # r' = r - B(r,q) p - B(r,p) q   (char 2; B(p,q)=1)
            rr = r ^ gf.vmul(p, B(r, q)) ^ gf.vmul(q, B(r, p))
            newR.append(rr)
        R = newR
    rows = []
    for p, q in basis:
        rows.append(gf.matmul(G, q.reshape(-1, 1)).ravel())  # x -> B(x,q) = a-coefficient
        rows.append(gf.matmul(G, p.reshape(-1, 1)).ravel())  # x -> B(x,p) = b-coefficient
    Psi = np.array(rows, dtype=np.int64).reshape(len(rows), N)
    return Psi


def Jmat(r):
    J = np.zeros((r, r), dtype=np.int64)
    for k in range(0, r, 2):
        J[k, k + 1] = J[k + 1, k] = 1
    return J


# ---------------------------------------------------------------- loaders
def _fams_from_obj(d, src):
    out = []
    if isinstance(d, list):
        for t, e in enumerate(d):
            out += _fams_from_obj(e, f"{src}#{t}")
        return out
    if "families" in d:
        for t, e in enumerate(d["families"]):
            fam = e["family"] if isinstance(e, dict) else e
            out.append((f"{src}#{t}", d.get("a"), d.get("b"), fam))
    elif "family" in d:
        out.append((src, d.get("a"), d.get("b"), d["family"]))
    return out


def load_json(rel):
    p = os.path.join(CB, rel)
    with open(p) as fh:
        d = json.load(fh)
    return _fams_from_obj(d, rel.replace("\\", "/"))


def load_jsonl(rel, limit=None):
    p = os.path.join(CB, rel)
    out = []
    with open(p) as fh:
        for t, line in enumerate(fh):
            if limit is not None and t >= limit:
                break
            line = line.strip()
            if not line:
                continue
            d = json.loads(line)
            if "family" in d:
                out.append((f"{rel}#{t}", d.get("a"), d.get("b"), d["family"]))
    return out


def stored():
    out = []
    for sub in ["data", "b/data", "c/data"]:
        for fn in sorted(os.listdir(os.path.join(CB, sub))):
            if fn.endswith(".json"):
                try:
                    out += load_json(f"{sub}/{fn}")
                except Exception:
                    pass
    return out


def mkfam(rec):
    name, a, b, fam = rec
    F = Fam(fam)
    return name, F


# ---------------------------------------------------------------- generators
def random_valid(a, b, N, rng, tries=4000, maxm=None, Tpool=None):
    """random greedy valid family on [N]."""
    items = []
    fam = Fam([], a, b)
    for _ in range(tries):
        if maxm and len(items) >= maxm:
            break
        if Tpool:
            T = set(rng.choice(Tpool))
        else:
            T = set(rng.sample(range(N), 2))
        rest = [x for x in range(N) if x not in T]
        if len(rest) < (a - 2) + (b - 2):
            break
        pts = rng.sample(rest, (a - 2) + (b - 2))
        A = T | set(pts[:a - 2])
        B = T | set(pts[a - 2:])
        cand = Fam(items + [(sorted(A), sorted(B))], a, b)
        if valid_literal(cand):
            items.append((sorted(A), sorted(B)))
    return Fam(items, a, b)
