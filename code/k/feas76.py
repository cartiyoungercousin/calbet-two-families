"""CP-SAT feasibility: strong-valid PM family on N=a+b-1 points with m >= f+1 (plain model: T-graph ⊆ PM).
Proven redundant cuts: R00 (Theorem R per r), R1 (m - t_P <= f, apex triangles), Bollobas per T.
Symmetry: point 0 is a most popular r (the PM automorphism group is transitive on points).
usage: feas76.py a b time workers [allT]"""
import sys, json, time
from math import comb
from ortools.sat.python import cp_model
from pmlib import items, conflicts, f_ab, valid_literal
a, b, tl, W = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
extra = sys.argv[5:]
it = items(a, b); E = conflicts(a, b, it); m = len(it); N = a + b - 1; F = f_ab(a, b)
md = cp_model.CpModel(); x = [md.NewBoolVar(f"x{i}") for i in range(m)]
for i, j in E: md.AddBoolOr([x[i].Not(), x[j].Not()])
tot = sum(x)
md.Add(tot >= F + 1)
rc = [sum(x[i] for i in range(m) if it[i][3] == z) for z in range(N)]
for z in range(N):
    md.Add(rc[z] <= F)
    if z: md.Add(rc[0] >= rc[z])
for t in range(N // 2):
    tc = sum(x[i] for i in range(m) if it[i][2] == t)
    md.Add(tc <= comb(a + b - 4, a - 2))
    md.Add(tot - tc <= F)
    if 'allT' in extra: md.Add(tc >= 1)
s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = W
s.parameters.log_search_progress = True; s.parameters.log_to_stdout = True
t0 = time.time(); st = s.Solve(md)
ok = st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
fam = [(it[i][0], it[i][1]) for i in range(m) if s.Value(x[i])] if ok else []
print("RESULT", json.dumps(dict(a=a, b=b, extra=extra, status=s.StatusName(st), m=len(fam), valid=valid_literal(fam) if fam else None, time=round(time.time()-t0,1))))
if fam:
    json.dump([[sorted(A), sorted(B)] for A, B in fam], open(f"logs/feas_{a}_{b}_FOUND.json", "w"))
