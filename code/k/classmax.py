"""Exact max of a class {ZS ⊆ S_i, ZC ⊆ C_i} under the strong PM conflicts (CP-SAT).
usage: classmax.py a b ZS ZC time workers   (ZS/ZC comma lists or '-')"""
import sys, json, time
from ortools.sat.python import cp_model
from pmlib import items, conflicts, f_ab, valid_literal
from cuts import class_cuts

a, b = int(sys.argv[1]), int(sys.argv[2])
ZS = set() if sys.argv[3] == '-' else set(map(int, sys.argv[3].split(',')))
ZC = set() if sys.argv[4] == '-' else set(map(int, sys.argv[4].split(',')))
tl, W = float(sys.argv[5]), int(sys.argv[6])
allit = items(a, b)
it = [t for t in allit if ZS <= (t[0] - t[1]) and ZC <= (t[1] - t[0])]
E = conflicts(a, b, it); m = len(it)
md = cp_model.CpModel()
x = [md.NewBoolVar(f"x{i}") for i in range(m)]
for i, j in E:
    md.AddBoolOr([x[i].Not(), x[j].Not()])
cuts = class_cuts(a, b, it)
for cl, bd, _ in cuts:
    md.Add(sum(x[i] for i in cl) <= bd)
md.Maximize(sum(x))
s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = W
s.parameters.log_search_progress = True; s.parameters.log_to_stdout = True
t0 = time.time(); st = s.Solve(md)
ok = st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
fam = [(it[i][0], it[i][1]) for i in range(m) if s.Value(x[i])] if ok else []
res = dict(a=a, b=b, ZS=sorted(ZS), ZC=sorted(ZC), items=m, edges=len(E), status=s.StatusName(st),
           obj=s.ObjectiveValue() if ok else None, bound=s.BestObjectiveBound(), time=round(time.time() - t0, 1),
           valid=valid_literal(fam) if fam else None, family=[[sorted(A), sorted(B)] for A, B in fam])
print("RESULT", json.dumps({k: v for k, v in res.items() if k != 'family'}))
tag = f"{a}_{b}_S{''.join(map(str,sorted(ZS)))}_C{''.join(map(str,sorted(ZC)))}"
with open(f"logs/classmax_{tag}.json", "w") as fh:
    json.dump(res, fh)
