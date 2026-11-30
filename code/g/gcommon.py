"""Agent G: shared helpers for |X| = n+1, U = X families.

Key formula (CALBET_G.md section 1): for such a family, with phi : K^X -> K^n of kernel <v> and
F a 2-form on K^n, G = phi^T F phi (alternating, G v = 0), the meet matrix is (up to a nonzero
global constant)
    M_ij = G(W_ij) * v(r_ij)   if |A_i & B_j| = 2 (W_ij = A_i & B_j, {r_ij} = X - (A_i | B_j)),
    M_ij = 0                   if |A_i & B_j| >= 3.
Families: lists of (A, B) bitmasks over points 0..N-1."""
import os, sys, json, glob, random
from itertools import combinations
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "referee2"))
sys.path.insert(0, os.path.join(HERE, "..", "referee"))
import gf                                   # numpy GF(2^16)
import rfam
from rfam import pc, elems, bits, Fam, f_bound
import numpy as np

CAL = os.path.join(HERE, "..")


def relabel(items):
    X = 0
    for A, B in items:
        X |= A | B
    pts = elems(X)
    mp = {p: t for t, p in enumerate(pts)}
    def rb(S):
        return bits(mp[p] for p in elems(S))
    return [(rb(A), rb(B)) for A, B in items]


def norm(items):
    """relabel to 0..N-1 and transpose so that a <= b."""
    items = relabel(items)
    a, b = pc(items[0][0]), pc(items[0][1])
    if a > b:
        items = [(B, A) for A, B in items]
        a, b = b, a
    return items, a, b


def is_np1(items):
    X = U = 0
    for A, B in items:
        X |= A | B; U |= A & B
    a, b = pc(items[0][0]), pc(items[0][1])
    return X == U and pc(X) == a + b - 1


def _jsonl(path, tag, limit=None, key="family"):
    out = []
    for t, l in enumerate(open(path)):
        if limit is not None and t >= limit:
            break
        r = json.loads(l)
        out.append((f"{tag}#{t}", [(bits(A), bits(B)) for A, B in r[key]]))
    return out


def load_set(which, limit=None):
    """which in: np1 | pm | fcores | cex | pmnodisj | jsonl path. Returns [(name, items, a, b)] of
    |X| = n+1, U = X families (others dropped), normalised."""
    raw = []
    if which in ("np1", "pm"):
        for p in sorted(glob.glob(os.path.join(CAL, "d", "logs", which + "_*.jsonl"))):
            raw += _jsonl(p, os.path.basename(p), limit)
    elif which == "fcores":
        p = os.path.join(CAL, "f", "logs", "reduce_np1pm_full.jsonl")
        k = 0
        for l in open(p):
            r = json.loads(l)
            for t, c in enumerate(r["cores"]):
                if c["nonU"] == 0 and c["excess"] == 1:
                    raw.append((f"{r['name']}/core{t}", [(bits(A), bits(B)) for A, B in c["items"]]))
                    k += 1
            if limit is not None and k >= limit:
                break
        for p in ("reduce_small.jsonl", "reduce_hard.jsonl"):
            for l in open(os.path.join(CAL, "f", "logs", p)):
                r = json.loads(l)
                for t, c in enumerate(r.get("cores", [])):
                    if c["nonU"] == 0 and c["excess"] == 1:
                        raw.append((f"{r['name']}/core{t}", [(bits(A), bits(B)) for A, B in c["items"]]))
    elif which == "cex":
        d = json.load(open(os.path.join(CAL, "d", "data", "n1_counterexamples.json")))
        fl = d["families"] if isinstance(d, dict) else d
        raw = [(f"n1cex#{t}", [(bits(A), bits(B)) for A, B in r["family"]]) for t, r in enumerate(fl)]
    elif which == "pmnodisj":
        d = json.load(open(os.path.join(CAL, "e", "data", "pm_no_disjoint_mu.json")))
        d = d.get("families", [d]) if isinstance(d, dict) else d
        raw = [(f"pmnodisj#{t}", [(bits(A), bits(B)) for A, B in (r["family"] if isinstance(r, dict) else r)])
               for t, r in enumerate(d)]
    else:
        raw = _jsonl(which, os.path.basename(which), limit)
    out = []
    for name, items in raw:
        if not items:
            continue
        items, a, b = norm(items)
        if is_np1(items):
            out.append((name, items, a, b))
    return out


class S:
    """structure of an n+1, U = X family."""
    def __init__(self, items):
        self.items = items
        self.m = len(items)
        X = 0
        for A, B in items:
            X |= A | B
        self.X = X
        self.N = pc(X)
        self.a, self.b = pc(items[0][0]), pc(items[0][1])
        self.n = self.a + self.b - 2
        assert self.N == self.n + 1
        self.T = [A & B for A, B in items]
        self.Ts = set(self.T)
        self.r = [elems(X & ~(A | B))[0] for A, B in items]
        self.R = sorted(set(self.r))
        self.arcs = {}      # (i,j) -> (W mask, r_ij)
        for i, (Ai, _) in enumerate(items):
            for j, (_, Bj) in enumerate(items):
                if i == j:
                    continue
                W = Ai & Bj
                if pc(W) == 2:
                    self.arcs[(i, j)] = (W, elems(X & ~(Ai | Bj))[0])
        self.lab = {}
        for (i, j), (W, r) in self.arcs.items():
            self.lab.setdefault(W, []).append((i, j))

    def valid(self):
        return rfam.valid_fast(Fam(self.items))


def M_of(s, G, v):
    """M_ij = G(W_ij) v(r_ij) on arcs, G(T_i) v(r_i) on the diagonal (numpy GF(2^16))."""
    M = np.zeros((s.m, s.m), dtype=np.int64)
    for i in range(s.m):
        u, w = elems(s.T[i]); M[i, i] = gf.mul(int(G[u, w]), int(v[s.r[i]]))
    for (i, j), (W, r) in s.arcs.items():
        u, w = elems(W); M[i, j] = gf.mul(int(G[u, w]), int(v[r]))
    return M


def generic_Gv(N, rng):
    """generic (G, v): phi random n x N, F random alternating, G = phi^T F phi, v = ker phi."""
    n = N - 1
    phi = gf.rndmat(n, N, rng)
    F = np.zeros((n, n), dtype=np.int64)
    for p, q in combinations(range(n), 2):
        F[p, q] = F[q, p] = gf.rnd(rng)
    G = gf.matmul(gf.matmul(phi.T.copy(), F), phi)
    for x in range(N):
        G[x, x] = 0
    ker = gf.nullspace(phi)
    assert ker.shape[0] == 1
    return G, ker[0], phi, F


def tutte(N, edges, rng, w=None):
    """random-weight Tutte (alternating) matrix on the given edges (masks)."""
    G = np.zeros((N, N), dtype=np.int64)
    for e in edges:
        u, x = elems(e)
        c = gf.rnd(rng) if w is None else w[e]
        G[u, x] = G[x, u] = c
    return G


def kernel_vec(G, rng):
    """a random vector in ker G (None if trivial)."""
    K = gf.nullspace(G)
    if K.shape[0] == 0:
        return None
    v = np.zeros(G.shape[0], dtype=np.int64)
    for row in K:
        v ^= gf.vmul(row, gf.rnd(rng))
    return v


def is_acyclic(m, arcs):
    adj = [[] for _ in range(m)]
    indeg = [0] * m
    for i, j in arcs:
        adj[i].append(j); indeg[j] += 1
    st = [i for i in range(m) if indeg[i] == 0]; seen = 0
    while st:
        u = st.pop(); seen += 1
        for w in adj[u]:
            indeg[w] -= 1
            if indeg[w] == 0:
                st.append(w)
    return seen == m


def topo(m, arcs):
    adj = [[] for _ in range(m)]
    indeg = [0] * m
    for i, j in arcs:
        adj[i].append(j); indeg[j] += 1
    st = [i for i in range(m) if indeg[i] == 0]; out = []
    while st:
        u = st.pop(); out.append(u)
        for w in adj[u]:
            indeg[w] -= 1
            if indeg[w] == 0:
                st.append(w)
    return out if len(out) == m else None


def nx_graph(N, edges):
    import networkx as nx
    H = nx.Graph(); H.add_nodes_from(range(N))
    for e in edges:
        H.add_edge(*elems(e))
    return H


def has_pm_minus(N, edges, r):
    import networkx as nx
    H = nx_graph(N, edges); H.remove_node(r)
    return 2 * len(nx.max_weight_matching(H, maxcardinality=True)) == N - 1
