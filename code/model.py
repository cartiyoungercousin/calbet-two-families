"""Exact maximum |I| for Calbet's conjecture on a ground set [N] (CP-SAT / SAT).

Items: all (A,B) with A,B subsets of [N], |A|=a, |B|=b, |A&B|=2. x_it = item chosen.
Auxiliaries: e_P (2-set P equals some chosen T), c_v (v lies in some chosen T).
Constraints for ordered chosen pair (i,j), W = A_i & B_j:
  W subset of T_i or T_j (incl. W empty)  -> x_i + x_j <= 1
  else |W| = 1, W={v}                     -> x_i + x_j + c_v <= 2
  else |W| = 2                            -> x_i + x_j + e_W <= 2
  e_P >= x_k for T_k = P ;  c_v >= e_P for v in P.
(|W| >= 3 never violates.)  This is equivalent to condition 2 with k over all of I."""
from itertools import combinations
from math import comb
import sys, time, json

def items(N, a, b, restricted_cover=False):
    X = range(N)
    out = []
    for T in combinations(X, 2):
        rest = [x for x in X if x not in T]
        for Ap in combinations(rest, a - 2):
            rest2 = [x for x in rest if x not in Ap]
            for Bp in combinations(rest2, b - 2):
                A = frozenset(T) | frozenset(Ap)
                B = frozenset(T) | frozenset(Bp)
                out.append((A, B, frozenset(T)))
    return out

def conflicts(its):
    """Yield (i, j, kind, key): kind 'pair' or 'v' (key=v) or 'e' (key=frozenset)."""
    m = len(its)
    # index by A to speed up: |A_i & B_j| <= 2 needed
    for i in range(m):
        Ai, _, Ti = its[i]
        for j in range(m):
            if i == j:
                continue
            Bj, Tj = its[j][1], its[j][2]
            W = Ai & Bj
            if len(W) >= 3:
                continue
            if W <= Ti or W <= Tj:
                yield i, j, 'pair', None
            elif len(W) == 1:
                yield i, j, 'v', next(iter(W))
            else:
                yield i, j, 'e', W

def solve_cpsat(N, a, b, lb=None, time_limit=3600, workers=6, hint=None, fix_ub=None, log=True):
    from ortools.sat.python import cp_model
    its = items(N, a, b)
    M = cp_model.CpModel()
    x = [M.NewBoolVar(f"x{i}") for i in range(len(its))]
    Ps = sorted({t for _, _, t in its}, key=sorted)
    e = {P: M.NewBoolVar("e" + "_".join(map(str, sorted(P)))) for P in Ps}
    c = {v: M.NewBoolVar(f"c{v}") for v in range(N)}
    for i, (_, _, T) in enumerate(its):
        M.AddImplication(x[i], e[T])
    for P in Ps:
        for v in P:
            M.AddImplication(e[P], c[v])
    npair = ntri = 0
    seen = set()
    for i, j, kind, key in conflicts(its):
        if kind == 'pair':
            k = (min(i, j), max(i, j))
            if k in seen:
                continue
            seen.add(k)
            M.AddBoolOr([x[i].Not(), x[j].Not()]); npair += 1
        elif kind == 'v':
            M.AddBoolOr([x[i].Not(), x[j].Not(), c[key].Not()]); ntri += 1
        else:
            M.AddBoolOr([x[i].Not(), x[j].Not(), e[key].Not()]); ntri += 1
    obj = sum(x)
    if fix_ub is not None:
        M.Add(obj >= fix_ub)
    else:
        M.Maximize(obj)
    if lb is not None and fix_ub is None:
        M.Add(obj >= lb)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_workers = workers
    s.parameters.symmetry_level = 4
    t0 = time.time()
    st = s.Solve(M)
    fam = [(sorted(its[i][0]), sorted(its[i][1])) for i in range(len(its)) if s.BooleanValue(x[i])] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
    return dict(N=N, a=a, b=b, items=len(its), npair=npair, ntri=ntri, status=s.StatusName(st),
                obj=(s.ObjectiveValue() if fix_ub is None and fam is not None else (len(fam) if fam else None)),
                bound=(s.BestObjectiveBound() if fix_ub is None else None), secs=round(time.time() - t0, 1)), fam

if __name__ == "__main__":
    a, b, N = map(int, sys.argv[1:4])
    tl = float(sys.argv[4]) if len(sys.argv) > 4 else 3600
    res, fam = solve_cpsat(N, a, b, time_limit=tl)
    from check import f, check
    res["f"] = f(a, b)
    if fam:
        res["check"] = check(fam, a, b)[0]
        json.dump(dict(a=a, b=b, N=N, family=fam), open(f"data/opt_a{a}_b{b}_N{N}.json", "w"))
    print(json.dumps(res), flush=True)
