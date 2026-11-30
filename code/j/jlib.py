"""Agent J: helpers.  Uses the referee-3 library (GF(2^16), literal validity, literal meet matrix).
Families: lists of (A, B) bitmasks, normalised to a <= b.  Paths relative to this file."""
import os, sys, json, random
from itertools import combinations
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
CAL = os.path.normpath(os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(CAL, "referee3"))
import r3lib as R
from r3lib import pc, el, bm, smul, det, rank, rnd, mul, matmul, f_ab, valid_literal, meet_literal


def load_excess():
    """All excess cores: H's 171 stored, 74 generated, 3 survivors, and J's own (if present)."""
    out = []
    srcs = [("h/data/cores_excess.jsonl", "hst"), ("h/data/gen_cores_run1.jsonl", "hg1"),
            ("h/data/gen_cores_run2.jsonl", "hg2"), ("h/data/survivors.jsonl", "hsv")]
    for p in os.listdir(os.path.join(HERE, "data")):
        if p.startswith("jcores") and p.endswith(".jsonl"):
            srcs.append(("j/data/" + p, "j:" + p[:-6]))
    for rel, tag in srcs:
        path = os.path.join(CAL, rel)
        if not os.path.exists(path):
            continue
        for t, l in enumerate(open(path)):
            r = json.loads(l)
            if "items" not in r:
                continue
            it = [(bm(A), bm(B)) for A, B in r["items"]]
            it = R.norm(it)
            out.append((f"{tag}#{t}:{r.get('name', '')}", it))
    return out


class Info:
    def __init__(self, items):
        self.items = items; self.m = len(items)
        X = U = 0
        for A, B in items:
            X |= A | B; U |= A & B
        self.X, self.U = X, U
        self.N = pc(X); self.a = pc(items[0][0]); self.b = pc(items[0][1])
        self.n = self.a + self.b - 2; self.e = self.N - self.n
        self.T = [A & B for A, B in items]
        self.Tset = sorted(set(self.T))
        self.S = [A & ~(A & B) for A, B in items]
        self.Cc = [B & ~(A & B) for A, B in items]
        self.Y = [A | B for A, B in items]
        self.Rm = [X & ~(A | B) for A, B in items]

    def tdeg(self):
        d = {u: 0 for u in el(self.U)}
        for P in self.Tset:
            for u in el(P):
                d[u] += 1
        return d

    def is_pm_of_U(self):
        return all(v == 1 for v in self.tdeg().values())

    def DK(self, K):
        """arcs i->j of D_K: |A_i & B_j| <= 2 and (A_i & B_j) has a point outside K."""
        arcs = []
        for i, (Ai, _) in enumerate(self.items):
            for j, (_, Bj) in enumerate(self.items):
                if i != j:
                    W = Ai & Bj
                    if pc(W) <= 2 and (W & ~K):
                        arcs.append((i, j))
        return arcs


def sccs(m, arcs):
    adj = [[] for _ in range(m)]
    for i, j in arcs:
        adj[i].append(j)
    idx = [None] * m; low = [0] * m; on = [False] * m; st = []; out = []; c = [0]
    sys.setrecursionlimit(10000)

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


def phiK(info, K, rng, Pspec=None):
    """phi: identity on K (ordered), random columns for outside points (or Pspec[x] vectors)."""
    Kl = el(K); n = info.n; assert len(Kl) == n
    pos = {u: t for t, u in enumerate(Kl)}
    phi = np.zeros((n, 64), dtype=np.int64)
    for u in Kl:
        phi[pos[u], u] = 1
    for x in el(info.X & ~K):
        if Pspec is not None and x in Pspec:
            phi[:, x] = Pspec[x]
        else:
            phi[:, x] = [rnd(rng) for _ in range(n)]
    return phi[:, :max(el(info.X)) + 1], pos


def F_on(info, K, pos, rng, support=None, gvals=None):
    """2-form on K^n supported on the T-pairs inside K (or a given support of pairs inside K)."""
    n = info.n
    F = np.zeros((n, n), dtype=np.int64)
    sup = support if support is not None else [P for P in info.Tset if P & ~K == 0]
    for P in sup:
        u, w = el(P)
        g = gvals[P] if gvals is not None and P in gvals else rnd(rng)
        F[pos[u], pos[w]] = F[pos[w], pos[u]] = g
    return F


def N1det(info, K, rng, tries=2, block=None):
    """det of the T_K-top meet matrix at a random point (retry on zero).  block: restrict to items."""
    for _ in range(tries):
        phi, pos = phiK(info, K, rng)
        F = F_on(info, K, pos, rng)
        fam = R.Fam(info.items)
        M = meet_literal(fam, phi, F)
        if block is not None:
            M = M[np.ix_(block, block)]
        d = det(M)
        if d:
            return d, M
    return 0, M
