"""Cycle criterion (CALBET_G.md section 3, Theorem C): |X| = n+1, U = X.  If there is a set E of
non-T pairs such that
  (i)  every T-edge {u,u'} lies on a cycle of H = T + E (u, u' connected in H - uu'), and
  (ii) the arcs labelled by pairs of E form an acyclic digraph,
then det M != 0 (G supported on H with h_e = g_e v_u v_w a generic cycle-space vector, v of full
support), so m <= f.
Search: CP-SAT (one unit flow u -> u' in H - uu' per T-pair; order positions).  Pairs labelling no
arc are always allowed.  Every solution is rebuilt numerically (h from random cycle combinations,
g_e = h_e/(v_u v_w)) and M is checked triangular with nonzero diagonal and det != 0.
Usage: py cyccrit.py out.jsonl set ..."""
import sys, json, random, time
from itertools import combinations
import numpy as np
import networkx as nx
from gcommon import *
from ortools.sat.python import cp_model


def search(s, tlim=30.0, minimize=True):
    N = s.N; pts = list(range(N))
    pairs = [(1 << u) | (1 << w) for u, w in combinations(pts, 2)]
    md = cp_model.CpModel()
    pos = [md.NewIntVar(0, s.m - 1, f"p{i}") for i in range(s.m)]
    use = {}
    for e in pairs:
        if e in s.Ts:
            continue
        if e not in s.lab:
            use[e] = 1
        else:
            b = md.NewBoolVar(""); use[e] = b
            for (i, j) in s.lab[e]:
                md.Add(pos[i] < pos[j]).OnlyEnforceIf(b)
    for P in s.Ts:
        u0, u1 = elems(P)
        f = {}
        for e in pairs:
            if e == P:
                continue
            a_, b_ = elems(e)
            cap = 1 if e in s.Ts else use[e]
            for (p_, q_) in ((a_, b_), (b_, a_)):
                fv = md.NewBoolVar(""); f[(p_, q_)] = fv
                if cap is not 1:
                    md.AddImplication(fv, cap)
        for z in pts:
            out_ = sum(f[(z, y)] for y in pts if (z, y) in f)
            in_ = sum(f[(y, z)] for y in pts if (y, z) in f)
            md.Add(out_ - in_ == (1 if z == u0 else -1 if z == u1 else 0))
    if minimize:
        md.Minimize(sum(b for b in use.values() if b is not 1))
    S_ = cp_model.CpSolver(); S_.parameters.max_time_in_seconds = tlim; S_.parameters.num_workers = 1
    st = S_.Solve(md)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return ("UNSAT" if st == cp_model.INFEASIBLE else "UNKNOWN"), None
    E = [e for e, b in use.items() if b is 1 or S_.Value(b)]
    return "OK", E


def build(s, E, rng):
    """generic cycle-space h on H = T + E, v full support, g_e = h_e/(v_u v_w)."""
    N = s.N
    Hg = nx.Graph(); Hg.add_nodes_from(range(N))
    for e in list(s.Ts) + list(E):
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
        g = gf.mul(val, gf.inv(gf.mul(int(v[u]), int(v[w])))) if val else 0
        G[u, w] = G[w, u] = g
    assert not gf.matmul(G, v.reshape(N, 1)).any()
    return G, v


def verify(s, E, rng, tries=3):
    why = ""
    for _ in range(tries):
        G, v = build(s, E, rng)
        M = M_of(s, G, v)
        nz = [(i, j) for (i, j) in s.arcs if M[i, j]]
        if not all(M[i, i] for i in range(s.m)):
            why = "diag"; continue
        if topo(s.m, nz) is None:
            return False, "cyclic"
        if gf.det(M):
            return True, "ok"
        why = "det0"
    return False, why


def one(name, items, a, b, rng, tlim=30.0):
    s = S(items)
    rec = dict(name=name, a=a, b=b, m=s.m, N=s.N, pm=len(s.Ts) * 2 == s.N)
    st, E = search(s, tlim)
    rec["status"] = st
    if st == "OK":
        nfree = sum(1 for e in E if e not in s.lab)
        rec["nE_lab"] = len(E) - nfree
        ok, why = verify(s, E, rng)
        if not ok:
            rec["status"] = "VERIFY_FAIL:" + why
        rec["E_lab"] = [elems(e) for e in E if e in s.lab]
    return rec


def _job(args):
    name, items, a, b, seed, tlim = args
    return one(name, items, a, b, random.Random(seed), tlim)


if __name__ == "__main__":
    from multiprocessing import Pool
    from collections import Counter
    out = open(sys.argv[1], "w")
    tlim = float(sys.argv[2]); sets = sys.argv[3:]
    jobs = []
    for which in sets:
        for k, (name, items, a, b) in enumerate(load_set(which)):
            jobs.append((name, items, a, b, k, tlim))
    c = Counter(); t0 = time.time()
    with Pool(9) as P:
        for rec in P.imap_unordered(_job, jobs, chunksize=4):
            out.write(json.dumps(rec) + "\n"); out.flush(); c[rec["status"]] += 1
    print(len(jobs), dict(c), round(time.time() - t0, 1))
