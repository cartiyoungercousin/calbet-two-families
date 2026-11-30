"""Theorem Q# (CALBET_G.md section 2): |X| = n+1, U = X, and the T-graph has a component with >= 3
vertices  =>  det M is not identically 0  =>  m <= f.

Construction tested here, for a pivot x (non-cut vertex of a component of size >= 3):
  K = X - x, v = e_x + p (p_u != 0), G_K supported on T_K (T-pairs avoiding x), G(x, .) = G_K p.
  (a) generic weights on T_K: every arc with W in K has entry 0, every nonzero off-diagonal entry
      is an x-arc, det M = prod_{i not in I_x} M_ii * det M[I_x], and det M != 0;
  (b) the special weights h = incidence^{-1}(qt), qt supported on N(x) (+1 point if x is a leaf),
      sum 0 on each component of T - x: then q = G_K p vanishes on the cross points Z_x and
      M[I_x] is diagonal with nonzero diagonal.
Every check is done with explicit GF(2^16) matrices (gcommon.M_of, verified against rmat).
Usage: py qsharp.py out.jsonl set1 [set2 ...]  (sets: np1 pm fcores cex pmnodisj or jsonl paths)"""
import sys, json, random, time
import networkx as nx
import numpy as np
from gcommon import *


def tgraph(s):
    H = nx.Graph(); H.add_nodes_from(range(s.N))
    for T in s.Ts:
        H.add_edge(*elems(T))
    return H


def pivots(s):
    """all x satisfying Q#(x): each component C of T - x with |C & N(x)| = 1, C & N(x) = {y},
    has a point outside Z_x + {y}."""
    H = tgraph(s); out = []
    for x in range(s.N):
        Nx = set(H[x]); Z = cross_points(s, x)
        Hk = H.copy(); Hk.remove_node(x)
        ok = True
        for C in nx.connected_components(Hk):
            ys = C & Nx
            if len(ys) == 1 and not (C - Z - ys):
                ok = False; break
        if ok:
            out.append(x)
    return out


def cross_points(s, x):
    Z = set()
    for (i, j), (W, r) in s.arcs.items():
        if (W >> x) & 1 and (s.T[i] >> x) & 1 and (s.T[j] >> x) & 1:
            Z.add(elems(W & ~(1 << x))[0])
    return Z


def solve_h(Hk, qt):
    """h on edges of forest-spanning Hk with sum_{e ni w} h_e = qt_w (char 2); qt sums to 0 per comp."""
    h = {}
    for C in nx.connected_components(Hk):
        Tr = nx.bfs_tree(Hk.subgraph(C), next(iter(C)))
        order = list(nx.topological_sort(Tr))[::-1]       # leaves first
        acc = {u: qt.get(u, 0) for u in C}
        for u in order:
            par = list(Tr.predecessors(u))
            if not par:
                assert acc[u] == 0, "component sum not zero"
                continue
            p_ = par[0]
            h[frozenset((u, p_))] = acc[u]
            acc[p_] ^= acc[u]
    return h


def build(s, x, rng, special):
    H = tgraph(s); N = s.N
    p = np.array([gf.rnd(rng) for _ in range(N)], dtype=np.int64); p[x] = 1
    Hk = H.copy(); Hk.remove_node(x)
    GK = np.zeros((N, N), dtype=np.int64)
    if not special:
        for u, w in Hk.edges():
            GK[u, w] = GK[w, u] = gf.rnd(rng)
    else:
        Nx = set(H[x]); Z = cross_points(s, x); qt = {}
        for C in nx.connected_components(Hk):
            ys = sorted(C & Nx)
            if not ys:
                continue
            if len(ys) == 1:
                u = sorted(C - Z - set(ys))[0]
                c = gf.rnd(rng); qt[ys[0]] = c; qt[u] = c
            else:
                cs = [gf.rnd(rng) for _ in ys[:-1]]
                last = 0
                for c in cs:
                    last ^= c
                if last == 0:
                    cs[0] ^= 1; last ^= 1
                for y, c in zip(ys, cs + [last]):
                    qt[y] = c
        h = solve_h(Hk, qt)
        for e, val in h.items():
            u, w = tuple(e)
            g = gf.mul(val, gf.inv(gf.mul(int(p[u]), int(p[w]))))
            GK[u, w] = GK[w, u] = g
    q = np.zeros(N, dtype=np.int64)
    for u in range(N):
        if u == x:
            continue
        acc = 0
        for w in range(N):
            if w != x and GK[u, w]:
                acc ^= gf.mul(int(GK[u, w]), int(p[w]))
        q[u] = acc
    G = GK.copy(); G[x, :] = q; G[:, x] = q; G[x, x] = 0
    v = p.copy()
    # sanity: G v = 0
    assert not gf.matmul(G, v.reshape(N, 1)).any()
    return G, v, q


def one(name, items, a, b, rng):
    s = S(items)
    rec = dict(name=name, a=a, b=b, m=s.m, N=s.N)
    H = tgraph(s)
    comps = [len(C) for C in nx.connected_components(H)]
    rec["pm"] = max(comps) <= 2
    piv = pivots(s)
    rec["npiv"] = len(piv)
    if not piv:
        rec["status"] = "no_pivot"; return rec
    # choose a non-cut vertex of a component of size >= 3 if possible (the theorem's pivot)
    cut = set(nx.articulation_points(H))
    big = [x for x in range(s.N) if len(nx.node_connected_component(H, x)) >= 3 and x not in cut]
    x = big[0] if big else piv[0]
    rec["x_theorem"] = bool(big)
    if big:
        assert x in piv, "theorem pivot not accepted by Q#"
    Ix = [i for i in range(s.m) if (s.T[i] >> x) & 1]
    rec["Ix"] = len(Ix)
    # (a) generic weights
    G, v, q = build(s, x, rng, special=False)
    M = M_of(s, G, v)
    offK = sum(1 for (i, j), (W, r) in s.arcs.items() if not (W >> x) & 1 and M[i, j])
    rest = [i for i in range(s.m) if i not in Ix]
    diag_rest = all(M[i, i] for i in rest)
    # only cycles inside I_x: arcs with nonzero entry must have x in A_i and x in B_j
    nzarcs = [(i, j) for (i, j) in s.arcs if M[i, j]]
    ok_supp = all((s.items[i][0] >> x) & 1 and (s.items[j][1] >> x) & 1 for i, j in nzarcs)
    dfull = gf.det(M)
    dblk = gf.det(M[np.ix_(Ix, Ix)]) if Ix else 1
    # (b) special weights: block diagonal
    G2, v2, q2 = build(s, x, rng, special=True)
    M2 = M_of(s, G2, v2)
    B2 = M2[np.ix_(Ix, Ix)]
    offblk = int(np.count_nonzero(B2 - np.diag(np.diag(B2))))
    diagblk = all(B2[t, t] for t in range(len(Ix)))
    offK2 = sum(1 for (i, j), (W, r) in s.arcs.items() if not (W >> x) & 1 and M2[i, j])
    rec.update(offK=offK, diag_rest=diag_rest, supp_ok=ok_supp, det_full=bool(dfull), det_block=bool(dblk),
               spec_offblock=offblk, spec_diag=diagblk, spec_offK=offK2)
    good = offK == 0 and diag_rest and ok_supp and dfull and dblk and offblk == 0 and diagblk and offK2 == 0
    rec["status"] = "OK" if good else "FAIL"
    return rec


if __name__ == "__main__":
    out = open(sys.argv[1], "w"); rng = random.Random(2026)
    from collections import Counter
    agg = Counter(); t0 = time.time()
    for which in sys.argv[2:]:
        fams = load_set(which)
        c = Counter()
        for name, items, a, b in fams:
            rec = one(name, items, a, b, rng)
            k = 0
            while rec["status"] == "FAIL" and k < 5:     # fresh random draws (a zero is a chance event)
                k += 1; rec = one(name, items, a, b, rng); rec["retries"] = k
            out.write(json.dumps(rec) + "\n")
            c[(rec["status"], "PM" if rec["pm"] else "nonPM", "odd" if rec["N"] % 2 else "even")] += 1
        print(which, len(fams), dict(c), round(time.time() - t0, 1), flush=True)
        agg.update(c)
    print("TOTAL", dict(agg))
