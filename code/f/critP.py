"""Agent F: Criterion P for U = X, |X| = n+1 (CALBET_F.md §4), odd |X| (n even).
Search (CP-SAT): an order (integer positions p_i) and, for every r in R = {r_i}, a perfect matching mu_r of
X - r such that every non-T edge e used by some mu_r is the label of FORWARD arcs only
(arc (i,j), |A_i & B_j| = 2, label e = A_i & B_j  =>  p_i < p_j).
Then H := 𝒯 + used edges has: H - r has a perfect matching for every r in R, so (generic G on H)
Proposition 4 applies.  Every solution is re-checked combinatorially (matchings, labels, order)."""
import sys, json, time
from itertools import combinations
from fcommon import *
from ortools.sat.python import cp_model


def arcs_labels(items):
    lab = {}
    for i, (Ai, _) in enumerate(items):
        for j, (_, Bj) in enumerate(items):
            if i != j:
                W = Ai & Bj
                if pc(W) == 2:
                    lab.setdefault(W, []).append((i, j))
    return lab


def solve(items, a, b, tlim=60.0):
    X = X_of(items); U = U_of(items); n = a + b - 2
    assert X == U and pc(X) == n + 1
    pts = elems(X); m = len(items)
    Ts = {A & B for A, B in items}
    R = sorted({elems(X & ~(A | B))[0] for A, B in items})
    lab = arcs_labels(items)
    md = cp_model.CpModel()
    p = [md.NewIntVar(0, m - 1, f"p{i}") for i in range(m)]
    use = {}
    def usev(e):
        if e not in use:
            use[e] = md.NewBoolVar(f"u{e}")
            for (i, j) in lab.get(e, []):
                md.Add(p[i] < p[j]).OnlyEnforceIf(use[e])
        return use[e]
    mv = {}
    for r in R:
        rest = [x for x in pts if x != r]
        es = [(1 << x) | (1 << y) for x, y in combinations(rest, 2)]
        for e in es:
            mv[(r, e)] = md.NewBoolVar("")
            if e not in Ts:
                md.AddImplication(mv[(r, e)], usev(e))
        for x in rest:
            md.AddExactlyOne([mv[(r, e)] for e in es if (e >> x) & 1])
    # prefer few used non-T edges
    md.Minimize(sum(use.values()))
    S = cp_model.CpSolver(); S.parameters.max_time_in_seconds = tlim; S.parameters.num_workers = 1
    st = S.Solve(md)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return ("UNSAT" if st == cp_model.INFEASIBLE else "UNKNOWN"), None
    order = sorted(range(m), key=lambda i: S.Value(p[i]))
    pos = {i: t for t, i in enumerate(order)}
    used = [e for e, v in use.items() if S.Value(v)]
    mus = {r: [e for (rr, e), v in mv.items() if rr == r and S.Value(v)] for r in R}
    # independent re-check
    H = set(Ts) | set(used)
    for r, mu in mus.items():
        cov = 0
        for e in mu:
            assert e in H and not (cov & e); cov |= e
        assert cov == X & ~(1 << r)
    for e in used:
        for (i, j) in lab.get(e, []):
            assert pos[i] < pos[j]
    return "OK", dict(order=order, used=[elems(e) for e in used])


def one(args):
    name, a, b, items = args
    items, a, b = norm_type(items, a, b)
    t0 = time.time()
    st, cert = solve(items, a, b)
    return dict(name=name, a=a, b=b, m=len(items), status=st, nused=len(cert["used"]) if cert else None,
                secs=round(time.time() - t0, 2))


if __name__ == "__main__":
    from multiprocessing import Pool
    # input: reduce_*.jsonl core files; take U = X, excess 1, odd |X| cores
    out = open(sys.argv[1], "w"); jobs = []
    for path in sys.argv[2:]:
        for l in open(path):
            r = json.loads(l)
            for t, c in enumerate(r["cores"]):
                n = c["a"] + c["b"] - 2
                if c["nonU"] == 0 and c["excess"] == 1 and (n + 1) % 2 == 1:
                    jobs.append((f"{r['name']}/core{t}", c["a"], c["b"], [(bits(A), bits(B)) for A, B in c["items"]]))
    agg = {}
    with Pool(11) as P:
        for rec in P.imap_unordered(one, jobs):
            out.write(json.dumps(rec) + "\n"); agg[rec["status"]] = agg.get(rec["status"], 0) + 1
    print(len(jobs), agg)
