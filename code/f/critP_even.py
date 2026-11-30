"""Agent F: Criterion P for EVEN |X| = n+1, U = X, generic form (CALBET_F §4.1): order + H = 𝒯 + used
non-T edges (labels of forward arcs only) with nu(H) <= n/2 (H has NO perfect matching; enforced lazily
by cutting found perfect matchings) and every r in R missed by a maximum matching, i.e. a matching of
size (N-2)/2 avoiding r.  Every solution re-checked with networkx."""
import sys, json, time
from itertools import combinations
import networkx as nx
from fcommon import *
from critP import arcs_labels
from ortools.sat.python import cp_model


def solve(items, a, b, rounds=40, tlim=20.0):
    X = X_of(items); pts = elems(X); m = len(items); N = len(pts)
    Ts = {A & B for A, B in items}
    R = sorted({elems(X & ~(A | B))[0] for A, B in items})
    lab = arcs_labels(items)
    cuts = []
    for _ in range(rounds):
        md = cp_model.CpModel()
        p = [md.NewIntVar(0, m - 1, "") for i in range(m)]
        use = {}
        def usev(e):
            if e not in use:
                use[e] = md.NewBoolVar("")
                for (i, j) in lab.get(e, []):
                    md.Add(p[i] < p[j]).OnlyEnforceIf(use[e])
            return use[e]
        allE = [(1 << x) | (1 << y) for x, y in combinations(pts, 2)]
        for r in R:
            es = [e for e in allE if not (e >> r) & 1]
            mv = {e: md.NewBoolVar("") for e in es}
            for e in es:
                if e not in Ts: md.AddImplication(mv[e], usev(e))
            for x in pts:
                if x != r: md.Add(sum(mv[e] for e in es if (e >> x) & 1) <= 1)
            md.Add(sum(mv.values()) == N // 2 - 1)
        for cut in cuts:
            md.AddBoolOr([usev(e).Not() for e in cut])
        md.Minimize(sum(use.values()))
        S = cp_model.CpSolver(); S.parameters.max_time_in_seconds = tlim; S.parameters.num_workers = 1
        st = S.Solve(md)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return "UNSAT" if st == cp_model.INFEASIBLE else "UNKNOWN"
        used = [e for e, v in use.items() if S.Value(v)]
        H = nx.Graph(); H.add_nodes_from(pts)
        H.add_edges_from(tuple(elems(e)) for e in set(Ts) | set(used))
        M = nx.max_weight_matching(H, maxcardinality=True)
        if 2 * len(M) == N:
            cut = [bits(e) for e in M if bits(e) not in Ts]
            if not cut:
                return "T_HAS_PM"
            cuts.append(cut); continue
        nu = len(M)
        order = sorted(range(m), key=lambda i: S.Value(p[i])); pos = {i: t for t, i in enumerate(order)}
        for r in R:
            H2 = H.copy(); H2.remove_node(r)
            assert len(nx.max_weight_matching(H2, maxcardinality=True)) == nu
        for e in used:
            for (i, j) in lab.get(e, []): assert pos[i] < pos[j]
        return "OK"
    return "ROUNDS"


def one(job):
    name, a, b, items = job
    return dict(name=name, status=solve(items, a, b))


if __name__ == "__main__":
    from multiprocessing import Pool
    jobs = []
    for path in sys.argv[2:]:
        for l in open(path):
            r = json.loads(l)
            for t, c in enumerate(r["cores"]):
                n = c["a"] + c["b"] - 2
                if c["nonU"] == 0 and c["excess"] == 1 and (n + 1) % 2 == 0:
                    items = [(bits(A), bits(B)) for A, B in c["items"]]
                    Ts = {A & B for A, B in items}
                    G = nx.Graph(); G.add_nodes_from(elems(X_of(items))); G.add_edges_from(tuple(elems(e)) for e in Ts)
                    if 2 * len(nx.max_weight_matching(G, maxcardinality=True)) < n + 1:
                        jobs.append((f"{r['name']}/core{t}", c["a"], c["b"], items))
    out = open(sys.argv[1], "w"); agg = {}
    with Pool(11) as P:
        for rec in P.imap_unordered(one, jobs):
            out.write(json.dumps(rec) + "\n"); agg[rec["status"]] = agg.get(rec["status"], 0) + 1
    print(len(jobs), agg)
