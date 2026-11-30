r"""Exact max of a family on [n+1] whose pairs are: any number of 'inside' items (U = [n]) plus a FIXED
set O of 'outside' items (U != [n]).  CP-SAT over the inside items (model as in ../model.py).
Mode t1: O = one outside item, for each of the 3 orbit representatives (label of point n in o).
Mode t2: O = {o1, o2}, o1 an orbit rep, o2 over orbit reps under the stabiliser of o1.
Usage: tcp.py a b t1|t2 [time_limit] [workers]"""
import sys, json, itertools, time
from ortools.sat.python import cp_model
sys.path.insert(0, '..')
from check import check, f
from randfam import all_items, to_sets

def pc(x): return bin(x).count('1')

def solve(a, b, O, inside, tl, workers, lb=None):
    n = a + b - 2; N = n + 1
    its = inside + O; nI = len(inside)
    M = cp_model.CpModel()
    x = [M.NewBoolVar('') for _ in inside] + [M.NewConstant(1) for _ in O]
    e = {}; u = {}
    for v in range(N): u[1 << v] = M.NewBoolVar('')
    for k, (s, t, c) in enumerate(its):
        if t not in e: e[t] = M.NewBoolVar('')
        M.AddImplication(x[k], e[t])
        for v in range(N):
            if t >> v & 1: M.AddImplication(x[k], u[1 << v])
    A = [s | t for s, t, c in its]; B = [c | t for s, t, c in its]; T = [t for s, t, c in its]
    for i in range(len(its)):
        for j in range(len(its)):
            if i == j: continue
            W = A[i] & B[j]
            if pc(W) > 2: continue
            if i >= nI and j >= nI:
                if pc(W) == 1: M.Add(u[W] == 0)
                elif W in e: M.Add(e[W] == 0)
                continue
            if W & ~T[i] == 0 or W & ~T[j] == 0: M.AddBoolOr([x[i].Not(), x[j].Not()])
            elif pc(W) == 1: M.AddBoolOr([x[i].Not(), x[j].Not(), u[W].Not()])
            elif W in e: M.AddBoolOr([x[i].Not(), x[j].Not(), e[W].Not()])
    # fixed-fixed pairs must be fine with respect to fixed T's only; check later by the checker
    # Theorem R (proved): the inside items form a restricted family, so at most f of them.
    M.Add(sum(x[:nI]) <= f(a, b))
    for P in set(t for s_, t, c in inside):  # Bollobas (S_i, C_i) for a fixed T: <= C(n-2, a-2)
        from math import comb
        M.Add(sum(x[k] for k in range(nI) if inside[k][1] == P) <= comb(n - 2, a - 2))
    if lb is not None: M.Add(sum(x[:nI]) >= lb)
    M.Maximize(sum(x[:nI]))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = workers
    s.parameters.symmetry_level = 4
    st = s.Solve(M)
    fam = None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        fam = to_sets([its[k] for k in range(len(its)) if k >= nI or s.BooleanValue(x[k])], N)
    return s.StatusName(st), (int(s.ObjectiveValue()) if fam else None), int(s.BestObjectiveBound()), fam

def perm_item(it, p):
    return tuple(sum(1 << p[q] for q in range(len(p)) if v >> q & 1) for v in it)

if __name__ == "__main__":
    a, b, mode = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    tl = float(sys.argv[4]) if len(sys.argv) > 4 else 600; W = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    LB = int(sys.argv[6]) if len(sys.argv) > 6 else None; ONLY = sys.argv[7] if len(sys.argv) > 7 else None
    n = a + b - 2; N = n + 1; full = (1 << n) - 1
    pool = all_items(a, b, N)
    inside = [it for it in pool if (it[0] | it[1] | it[2]) == full]
    outside = [it for it in pool if (it[0] | it[1] | it[2]) != full]
    reps = {}
    for it in outside:  # orbit rep: label of point n, missing point y = n-1, rest canonical
        lab = 'STC'[[bool(v >> n & 1) for v in it].index(True)]
        if lab not in reps and not ((it[0] | it[1] | it[2]) >> (n - 1) & 1): reps[lab] = it
    O1 = list(reps.values())
    if ONLY: O1 = [reps[ONLY]]
    jobs = [[o] for o in O1] if mode == 't1' else None
    if mode == 't2':
        jobs = []
        for o1 in O1:
            s1, t1, c1 = o1
            blocks = [[q for q in range(n) if v >> q & 1] for v in o1] + [[q for q in range(n) if not ((s1 | t1 | c1) >> q & 1)]]
            stab = []
            for ps in itertools.product(*[itertools.permutations(bk) for bk in blocks]):
                p = list(range(N))
                for bk, pb in zip(blocks, ps):
                    for q, r in zip(bk, pb): p[q] = r
                stab.append(p)
            seen = set()
            for o2 in outside:
                if o2 == o1: continue
                key = min(perm_item(o2, p) for p in stab)
                if key in seen: continue
                seen.add(key); jobs.append([o1, o2])
    import os
    if os.environ.get('SHARD'):
        k, K = map(int, os.environ['SHARD'].split('/')); jobs = jobs[k::K]
    print(json.dumps(dict(mode=mode, jobs=len(jobs))), flush=True)
    best = None; hist = {}; t0 = time.time(); unfinished = 0
    for O in jobs:
        Ofam = to_sets(O, N)
        if not check(Ofam, a, b)[0]: continue
        st, obj, bd, fam = solve(a, b, O, inside, tl, W, LB)
        print(json.dumps(dict(O=[list(o) for o in O], status=st, obj=obj, bound=bd)), flush=True) if mode == 't1' else None
        if st != 'OPTIMAL': unfinished += 1
        tot = (bd if st != 'OPTIMAL' else obj) + len(O)
        hist[tot] = hist.get(tot, 0) + 1
        if fam and check(fam, a, b)[0] and (best is None or len(fam) > len(best)): best = fam
        if fam and not check(fam, a, b)[0]: print('WARNING: invalid solution', flush=True)
    out = dict(a=a, b=b, mode=mode, f=f(a, b), upper_bound_hist=hist, best_found=len(best) if best else None,
               unfinished=unfinished, secs=round(time.time() - t0, 1))
    if best: json.dump(dict(a=a, b=b, family=best), open(f"data/tcp_a{a}_b{b}_{mode}.json", "w"))
    print(json.dumps(out), flush=True)
