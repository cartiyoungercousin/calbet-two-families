"""Agent L: valid-family generation with a prescribed T-graph (vectorised candidate filtering).

All candidates (T, S, C) with T an edge of the prescribed T-graph are enumerated once; adding an item
filters the live candidates by the two cross conditions A_c & B_i, A_i & B_c not in down(T).
Validity is always w.r.t. the full prescribed edge set (a superset of the family's own T-set), so
outputs are valid; they are re-checked literally by llib.valid by the callers that save them.
"""
import random
from itertools import combinations
import numpy as np


def bm(s):
    r = 0
    for x in s:
        r |= 1 << x
    return r


def tgraph_edges(N, kind, rng):
    pts = list(range(N))
    if isinstance(kind, list):
        return [bm(e) for e in kind]
    if kind == "pm":
        rng.shuffle(pts)
        E = [bm(pts[2 * k:2 * k + 2]) for k in range(N // 2)]
        if N % 2:
            E.append(bm([pts[-1], pts[0]]))      # one P3 component
        return E
    if kind.startswith("pmx"):                    # perfect matching plus k extra random edges
        k = int(kind[3:] or 1)
        E = set(tgraph_edges(N, "pm", rng))
        while len(E) < N // 2 + (N % 2) + k:
            u, w = rng.sample(pts, 2)
            E.add(bm([u, w]))
        return sorted(E)
    if kind == "random":                          # random edge cover with ~N*0.8 edges
        E = set()
        rng.shuffle(pts)
        for k in range(0, N - 1, 2):
            E.add(bm(pts[k:k + 2]))
        if N % 2:
            E.add(bm([pts[-1], pts[0]]))
        extra = rng.randint(0, N // 2)
        while extra > 0:
            u, w = rng.sample(range(N), 2)
            if bm([u, w]) not in E:
                E.add(bm([u, w])); extra -= 1
        return sorted(E)
    raise ValueError(kind)


class Cands:
    def __init__(self, a, b, N, edges):
        self.a, self.b, self.N = a, b, N
        self.edges = list(edges)
        U = 0
        for P in self.edges:
            U |= P
        self.U = U
        As, Bs, Ts = [], [], []
        full = list(range(N))
        for P in self.edges:
            rest = [x for x in full if not (P >> x) & 1]
            for S in combinations(rest, a - 2):
                Sm = bm(S)
                rest2 = [x for x in rest if not (Sm >> x) & 1]
                for C in combinations(rest2, b - 2):
                    As.append(P | Sm); Bs.append(P | bm(C)); Ts.append(P)
        self.A = np.array(As, dtype=np.int64)
        self.B = np.array(Bs, dtype=np.int64)
        self.T = np.array(Ts, dtype=np.int64)
        self.Tarr = np.array(sorted(set(self.edges)), dtype=np.int64)
        self.nc = len(As)

    def okW(self, W):
        pcw = np.bitwise_count(W)
        bad = (pcw == 0) | ((pcw == 1) & ((W & ~self.U) == 0)) | np.isin(W, self.Tarr)
        return ~bad

    def compat_with(self, A, B):
        return self.okW(self.A & B) & self.okW(A & self.B)


def okpair(A, B, A2, B2, U, Tset):
    for W in (A & B2, A2 & B):
        p = bin(W).count("1")
        if p == 0 or (p == 1 and W & ~U == 0) or W in Tset:
            return False
    return True


def grow(cands, items, rng, alive=None, weight=None, limit=None):
    """greedily add random live candidates to items until maximal (or limit)."""
    if alive is None:
        alive = np.ones(cands.nc, dtype=bool)
        for A, B in items:
            alive &= cands.compat_with(A, B)
            alive &= ~((cands.A == A) & (cands.B == B))
    items = list(items)
    while True:
        idx = np.flatnonzero(alive)
        if len(idx) == 0 or (limit is not None and len(items) >= limit):
            break
        if weight is not None:
            w = weight[idx]
            c = idx[rng.choices(range(len(idx)), weights=w)[0]] if w.sum() > 0 else idx[rng.randrange(len(idx))]
        else:
            c = idx[rng.randrange(len(idx))]
        A, B = int(cands.A[c]), int(cands.B[c])
        items.append((A, B))
        alive &= cands.compat_with(A, B)
        alive[c] = False
    return items, alive


def greedy_family(a, b, N, rng, tgraph="pm", maximal=True, cover=True, limit=None, cands=None):
    if cands is None:
        edges = tgraph_edges(N, tgraph, rng)
        cands = Cands(a, b, N, edges)
    items = []
    alive = np.ones(cands.nc, dtype=bool)
    if cover:     # one item per edge first, so that U is the full edge cover
        for P in rng.sample(cands.edges, len(cands.edges)):
            idx = np.flatnonzero(alive & (cands.T == P))
            if len(idx) == 0:
                continue
            c = idx[rng.randrange(len(idx))]
            A, B = int(cands.A[c]), int(cands.B[c])
            items.append((A, B))
            alive &= cands.compat_with(A, B)
            alive[c] = False
    items, alive = grow(cands, items, rng, alive, limit=limit if not maximal else None)
    return items
