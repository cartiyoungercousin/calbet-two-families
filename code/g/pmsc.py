"""PM case, strong-component certificate (CALBET_G.md section 3.3).

Family F_P (P = {z,z'} a T-pair): h in the cycle space of H = T + star(z) + star(z'), v of full
support, g_e = h_e/(v_u v_w).  Generic support digraph D_P = arcs whose label meets P.
det M = prod over strong components C of D_P of det M[C]   (each a polynomial on F_P).
 - |C| = 1: M_ii = G(T_i) v(r_i), nonzero.
 - C without an item with T_i = P: specialise h to the cycle space of T + star(z): D_star(z) is
   acyclic, every T-edge != P lies on a triangle z-w-w'.  Nonzero.
 - C with such an item: partition K' = Sa + Sb with some T-pair split, h on
   T + star(z,Sa) + star(z',Sb), labels {z,w} (w in Sb) and {z',w} (w in Sa) die; need the
   surviving arcs inside C acyclic (CP-SAT).
Every certificate is rebuilt and checked numerically: for each hard component, M[C] at its own
specialisation is triangular with nonzero diagonal; and det M on F_P (generic) is nonzero.
Usage: py pmsc.py out.jsonl set ..."""
import sys, json, random, time
from itertools import combinations
import numpy as np
import networkx as nx
from gcommon import *
from ortools.sat.python import cp_model


def label_meets(W, z, zp):
    return (W >> z) & 1 or (W >> zp) & 1


def sccs(nodes, arcs):
    D = nx.DiGraph(); D.add_nodes_from(nodes); D.add_edges_from(arcs)
    return [sorted(c) for c in nx.strongly_connected_components(D)]


def part_search(s, P, C, tlim):
    z, zp = elems(P)
    Kp = [u for u in range(s.N) if u not in (z, zp)]
    Cs = set(C)
    md = cp_model.CpModel()
    col = {u: md.NewBoolVar("") for u in Kp}         # True: u in Sa
    pos = {i: md.NewIntVar(0, len(C) - 1, "") for i in C}
    for (i, j), (W, r) in s.arcs.items():
        if i in Cs and j in Cs:
            if (W >> z) & 1:
                w = elems(W & ~(1 << z))[0]; md.Add(pos[i] < pos[j]).OnlyEnforceIf(col[w])
            elif (W >> zp) & 1:
                w = elems(W & ~(1 << zp))[0]; md.Add(pos[i] < pos[j]).OnlyEnforceIf(col[w].Not())
    spl = []
    for Q in s.Ts:
        if Q == P:
            continue
        u, w = elems(Q); b = md.NewBoolVar("")
        md.Add(col[u] != col[w]).OnlyEnforceIf(b); spl.append(b)
    md.AddBoolOr(spl)
    S_ = cp_model.CpSolver(); S_.parameters.max_time_in_seconds = tlim; S_.parameters.num_workers = 1
    st = S_.Solve(md)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None
    return {u for u in Kp if S_.Value(col[u])}


def build_h(s, edges, rng):
    """G, v with h a generic cycle-space vector of T + edges, v full support."""
    N = s.N
    Hg = nx.Graph(); Hg.add_nodes_from(range(N))
    for e in list(s.Ts) + list(edges):
        Hg.add_edge(*elems(e))
    h = {}
    for cyc in nx.cycle_basis(Hg):
        c = gf.rnd(rng)
        for k in range(len(cyc)):
            e = frozenset((cyc[k], cyc[(k + 1) % len(cyc)]))
            h[e] = h.get(e, 0) ^ c
    v = np.array([gf.rnd(rng) for _ in range(N)], dtype=np.int64)
    G = np.zeros((N, N), dtype=np.int64)
    for e, val in h.items():
        u, w = tuple(e)
        if val:
            G[u, w] = G[w, u] = gf.mul(val, gf.inv(gf.mul(int(v[u]), int(v[w]))))
    assert not gf.matmul(G, v.reshape(N, 1)).any()
    return G, v


def star(z, zp, N, Sa=None):
    out = []
    for w in range(N):
        if w in (z, zp):
            continue
        if Sa is None or w in Sa:
            out.append((1 << z) | (1 << w))
    return out


def check_component(s, C, edges, rng, tries=3):
    """M[C] at a generic point of F(edges): triangular with nonzero diagonal (support acyclic)."""
    for _ in range(tries):
        G, v = build_h(s, edges, rng)
        M = M_of(s, G, v)
        Cs = set(C)
        if not all(M[i, i] for i in C):
            continue
        nz = [(i, j) for (i, j) in s.arcs if i in Cs and j in Cs and M[i, j]]
        loc = {i: t for t, i in enumerate(C)}
        return topo(len(C), [(loc[i], loc[j]) for i, j in nz]) is not None
    return False


def try_pair(s, P, rng, tlim):
    z, zp = elems(P)
    arcs = [(i, j) for (i, j), (W, r) in s.arcs.items() if label_meets(W, z, zp)]
    comps = sccs(range(s.m), arcs)
    hard = []; info = dict(P=elems(P), ncomp=len(comps), big=sum(1 for c in comps if len(c) > 1))
    for C in comps:
        if len(C) == 1:
            continue
        if not any(s.T[i] == P for i in C):
            if not check_component(s, C, star(z, zp, s.N), rng):
                return False, dict(info, why="star_check_failed")
            continue
        Sa = part_search(s, P, C, tlim)
        if Sa is None:
            return False, dict(info, why="hard_component", size=len(C))
        Sb = set(range(s.N)) - Sa - {z, zp}
        edges = star(z, zp, s.N, Sa) + star(zp, z, s.N, Sb)
        if not check_component(s, C, edges, rng):
            return False, dict(info, why="part_check_failed")
        hard.append(len(C))
    # whole family F_P generic: det M != 0
    for _ in range(3):
        G, v = build_h(s, star(z, zp, s.N) + star(zp, z, s.N), rng)
        if gf.det(M_of(s, G, v)):
            return True, dict(info, hard=hard)
    return False, dict(info, why="generic_det0")


def one(name, items, a, b, rng, tlim=20.0):
    s = S(items)
    rec = dict(name=name, a=a, b=b, m=s.m, N=s.N)
    if len(s.Ts) * 2 != s.N:
        rec["status"] = "notPM"; return rec
    fails = []
    for P in sorted(s.Ts):
        ok, info = try_pair(s, P, rng, tlim)
        if ok:
            rec.update(status="OK", **info); return rec
        fails.append(info)
    rec.update(status="NONE", fails=fails); return rec


def _job(args):
    name, items, a, b, seed = args
    return one(name, items, a, b, random.Random(seed))


if __name__ == "__main__":
    from multiprocessing import Pool
    from collections import Counter
    out = open(sys.argv[1], "w"); jobs = []
    for which in sys.argv[2:]:
        for k, (name, items, a, b) in enumerate(load_set(which)):
            jobs.append((name, items, a, b, k))
    c = Counter(); t0 = time.time()
    with Pool(int(__import__("os").environ.get("NW", "8"))) as Pl:
        for rec in Pl.imap_unordered(_job, jobs, chunksize=4):
            out.write(json.dumps(rec) + "\n"); out.flush(); c[rec["status"]] += 1
    print(len(jobs), dict(c), round(time.time() - t0, 1))
