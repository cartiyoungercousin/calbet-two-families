"""(5,6) Hole-1 upper bound: CP-SAT max with allT, K1 cuts (m - t_P <= f), Theorem-D vertex-cover cuts
(R = Ta and R = Hd for every (x,w0)), Theorem R per r-class, Bollobas per T, and symmetry breaking
under Aut(PM) (order 2^5 * 5!): t_0 >= t_1 >= ... >= t_4 (pair permutations), and inside each pair
r-count(2k) >= r-count(2k+1) (pair swaps; these fix every t_k, so both are imposed together).
usage: cpsym.py a b time workers [hint=file.json]"""
import sys, json, time
from math import comb
from ortools.sat.python import cp_model
from pmlib import items, conflicts, f_ab, valid_literal
from d0cuts import hard_class

a, b, tl, W = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
opt = dict(e.split('=') for e in sys.argv[5:] if '=' in e)
K1D = int(opt.get('k1', 0))   # k1=1: use m - t_P <= f - 1 (K1 + Conjecture K, computed exact at (5,6))
NOVC = opt.get('vc', '1') == '0'
NOSYM = opt.get('sym', '1') == '0'
TMIN = int(opt.get('tmin', 1))   # tmin=2: only families with every t_P >= 2 (those with some t_P = 1 have m <= 75 by K1')
it = items(a, b); E = conflicts(a, b, it); m = len(it); N = a + b - 1; F = f_ab(a, b)
md = cp_model.CpModel(); x = [md.NewBoolVar(f"x{i}") for i in range(m)]
for i, j in E: md.AddBoolOr([x[i].Not(), x[j].Not()])
tot = sum(x)
tc = [sum(x[i] for i in range(m) if it[i][2] == t) for t in range(N // 2)]
rc = [sum(x[i] for i in range(m) if it[i][3] == z) for z in range(N)]
for t in range(N // 2):
    md.Add(tc[t] >= TMIN); md.Add(tc[t] <= comb(a + b - 4, a - 2)); md.Add(tot - tc[t] <= F - K1D)   # allT, Bollobas, K1
    if t and not NOSYM: md.Add(tc[t - 1] >= tc[t])
    if not NOSYM: md.Add(rc[2 * t] >= rc[2 * t + 1])
for z in range(N): md.Add(rc[z] <= F)
nvc = 0
for xx in ([] if NOVC else range(N)):
    cl = hard_class(it, xx)
    for w0 in range(N):
        if w0 in (xx, xx ^ 1): continue
        Ta = {i for i in range(m) if (cl[i] == "al" and w0 in it[i][0]) or (cl[i] == "Pi" and w0 in (it[i][0] - it[i][1]))}
        Hd = {i for i in range(m) if (cl[i] == "be" and w0 in it[i][1]) or (cl[i] == "Pi" and w0 in (it[i][1] - it[i][0]))}
        for R in (Ta, Hd):
            md.Add(sum(x[i] for i in range(m) if i not in R) <= F); nvc += 1
md.Maximize(tot)
s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = W
s.parameters.log_search_progress = True; s.parameters.log_to_stdout = True
print("vc cuts", nvc, flush=True)
t0 = time.time(); st = s.Solve(md)
ok = st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
fam = [(it[i][0], it[i][1]) for i in range(m) if s.Value(x[i])] if ok else []
res = dict(a=a, b=b, status=s.StatusName(st), obj=len(fam), bound=s.BestObjectiveBound(), time=round(time.time() - t0, 1),
           valid=valid_literal(fam) if fam else None, family=[[sorted(A), sorted(B)] for A, B in fam])
print("RESULT", json.dumps({k: v for k, v in res.items() if k != 'family'}))
json.dump(res, open(f"logs/cpsym_{a}_{b}_{opt.get('tag', 'run')}.json", "w"))
