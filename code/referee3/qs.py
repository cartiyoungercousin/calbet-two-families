"""Own implementation of the Q-sharp / Q-sharp-plus / Theorem C certificates (built from the
statements in CALBET_G, not from the agent's code)."""
import random, numpy as np
from r3lib import *


def struct_x(fam, x):
    adj = fam.tadj()
    Nx = set(adj[x])
    Ix = [i for i in range(fam.m) if (fam.T[i] >> x) & 1]
    Ixs = set(Ix)
    Z = set()
    for (i, j), (W, r) in fam.arcs.items():
        if i in Ixs and j in Ixs:
            assert (W >> x) & 1
            Z |= set(el(W)) - {x}
    return Nx, Ix, Z


def free_pairs(fam):
    labs = set(fam.lab.keys()); Ts = set(fam.Tset)
    pts = el(fam.X)
    return [bm(q) for q in combinations(pts, 2) if bm(q) not in labs and bm(q) not in Ts]


def H_edges(fam, x, plus=False):
    E = [P for P in fam.Tset if not (P >> x) & 1]
    if plus:
        E += [P for P in free_pairs(fam) if not (P >> x) & 1]
    return E


def qsharp_holds(fam, x, plus=False):
    Nx, Ix, Z = struct_x(fam, x)
    K = [u for u in el(fam.X) if u != x]
    comps = components(K, [tuple(el(e)) for e in H_edges(fam, x, plus)])
    for Cc in comps:
        cn = Cc & Nx
        if len(cn) == 1:
            y = next(iter(cn))
            if not (Cc - Z - {y}):
                return False
    return True


def noncut_big(fam):
    """vertices x that are non-cut vertices of a T-component with >= 3 vertices."""
    adj = fam.tadj(); pts = el(fam.X)
    comps = components(pts, [tuple(el(P)) for P in fam.Tset])
    out = []
    for Cc in comps:
        if len(Cc) < 3:
            continue
        for x in Cc:
            rest = Cc - {x}
            sub = components(list(rest), [(u, w) for u in rest for w in adj[u] if w in rest])
            if len(sub) == 1:
                out.append(x)
    return out


def solve_incidence(K, edges, qt):
    """h on edges (masks) with sum over edges at u of h_e = qt[u] for all u in K (char 2); None if impossible."""
    adj = {u: [] for u in K}
    for e in edges:
        u, w = el(e); adj[u].append((w, e)); adj[w].append((u, e))
    h = {e: 0 for e in edges}
    seen = set()
    for root in K:
        if root in seen:
            continue
        order = []; par = {root: None}; st = [root]; seen.add(root)
        while st:
            u = st.pop(); order.append(u)
            for w, e in adj[u]:
                if w not in seen:
                    seen.add(w); par[w] = (u, e); st.append(w)
        acc = {u: qt.get(u, 0) for u in order}
        for u in reversed(order):
            if par[u] is None:
                if acc[u] != 0:
                    return None
            else:
                pu, e = par[u]
                h[e] = acc[u]; acc[pu] ^= acc[u]
    return h


def special_point(fam, x, rng, plus=False):
    """Agent G's proof specialisation (Theorem Q#, steps 3-5).  Returns (G, v, info) or None."""
    N = fam.N
    Nx, Ix, Z = struct_x(fam, x)
    assert not (Z & Nx), "Z_x meets N(x)"
    K = [u for u in el(fam.X) if u != x]
    E = H_edges(fam, x, plus)
    comps = components(K, [tuple(el(e)) for e in E])
    qt = {}
    for Cc in comps:
        cn = sorted(Cc & Nx)
        if len(cn) == 0:
            continue
        if len(cn) >= 2:
            while True:
                vals = [rnd(rng) for _ in cn[:-1]]
                s = 0
                for t in vals:
                    s ^= t
                if s:
                    break
            for y, t in zip(cn, vals + [s]):
                qt[y] = t
        else:
            y = cn[0]
            cand = sorted(Cc - Z - {y})
            if not cand:
                return None
            qt[y] = 1; qt[rng.choice(cand)] = 1
    h = solve_incidence(K, E, qt)
    assert h is not None
    p = {u: rnd(rng) for u in K}
    G = np.zeros((N, N), dtype=np.int64)
    for e, he in h.items():
        u, w = el(e)
        G[u, w] = G[w, u] = smul(he, inv(smul(p[u], p[w])))
    v = np.zeros(N, dtype=np.int64); v[x] = 1
    for u in K:
        v[u] = p[u]
    pv = v.copy(); pv[x] = 0
    q = matmul(G, pv[:, None])[:, 0]       # q = G_K p (row/col x of G still 0)
    for u in K:
        G[x, u] = G[u, x] = q[u]
        assert smul(int(q[u]), p[u]) == qt.get(u, 0), "q~ not reached"
    assert not np.any(matmul(G, v[:, None])), "G v != 0"
    return G, v, (Nx, Ix, Z)


def generic_point(fam, x, rng, plus=False):
    N = fam.N
    K = [u for u in el(fam.X) if u != x]
    G = np.zeros((N, N), dtype=np.int64)
    for e in H_edges(fam, x, plus):
        u, w = el(e); G[u, w] = G[w, u] = rnd(rng)
    v = np.zeros(N, dtype=np.int64); v[x] = 1
    for u in K:
        v[u] = rnd(rng)
    pv = v.copy(); pv[x] = 0
    q = matmul(G, pv[:, None])[:, 0]
    for u in K:
        G[x, u] = G[u, x] = q[u]
    assert not np.any(matmul(G, v[:, None]))
    return G, v


# ---------------- Theorem C
def cycle_h(edges, rng):
    """random combination of the fundamental cycles of the graph (edges = masks)."""
    pts = sorted({u for e in edges for u in el(e)})
    par = {u: u for u in pts}
    def fd(u):
        while par[u] != u:
            par[u] = par[par[u]]; u = par[u]
        return u
    tree, non = [], []
    for e in edges:
        u, w = el(e)
        if fd(u) != fd(w):
            par[fd(u)] = fd(w); tree.append(e)
        else:
            non.append(e)
    tadj = {u: [] for u in pts}
    for e in tree:
        u, w = el(e); tadj[u].append((w, e)); tadj[w].append((u, e))
    def path(s, t):
        prev = {s: None}; st = [s]
        while st:
            u = st.pop()
            for w, e in tadj[u]:
                if w not in prev:
                    prev[w] = (u, e); st.append(w)
        out = []; u = t
        while prev[u] is not None:
            pu, e = prev[u]; out.append(e); u = pu
        return out
    h = {e: 0 for e in edges}
    for e in non:
        c = rnd(rng)
        u, w = el(e)
        for g in path(u, w) + [e]:
            h[g] ^= c
    return h


def thmC_point(fam, E, rng):
    N = fam.N
    edges = list(fam.Tset) + list(E)
    h = cycle_h(edges, rng)
    v = np.array([rnd(rng) for _ in range(N)], dtype=np.int64)
    G = np.zeros((N, N), dtype=np.int64)
    for e, he in h.items():
        u, w = el(e)
        G[u, w] = G[w, u] = smul(he, inv(smul(int(v[u]), int(v[w]))))
    assert not np.any(matmul(G, v[:, None]))
    return G, v, h


def thmC_hyp(fam, E):
    """(i) every T-edge on a cycle of T u E ; (ii) E-labelled arcs acyclic.  Returns (ok_i, topo order or None)."""
    Es = set(E)
    assert not (Es & set(fam.Tset))
    edges = list(fam.Tset) + list(Es)
    ok = True
    for P in fam.Tset:
        rest = [tuple(el(e)) for e in edges if e != P]
        comps = components(el(fam.X), rest)
        u, w = el(P)
        if not any(u in Cc and w in Cc for Cc in comps):
            ok = False; break
    arcs = [ij for W in Es for ij in fam.lab.get(W, [])]
    return ok, acyclic(fam.m, arcs)


def good_disjoint_mu(fam, cap=200000):
    """first perfect matching mu of X disjoint from T with acyclic mu-labelled arcs (None if none)."""
    pts = el(fam.X); Ts = set(fam.Tset)
    res = []; cnt = [0]
    def rec(unm, chosen, arcs):
        if cnt[0] > cap or res:
            return
        if not unm:
            res.append(list(chosen)); return
        u = unm[0]
        for w in unm[1:]:
            e = (1 << u) | (1 << w)
            if e in Ts:
                continue
            cnt[0] += 1
            na = arcs + fam.lab.get(e, [])
            if acyclic(fam.m, na) is not None:
                chosen.append(e)
                rec([z for z in unm if z not in (u, w)], chosen, na)
                chosen.pop()
    rec(pts, [], [])
    return res[0] if res else None
