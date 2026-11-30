import sys, json, time
from ortools.sat.python import cp_model
from pmlib import items, conflicts, valid_literal
a, b, z, tl = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
it = [t for t in items(a, b) if t[3] == z]
E = conflicts(a, b, it); m = len(it)
md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in range(m)]
for i, j in E: md.AddBoolOr([x[i].Not(), x[j].Not()])
md.Maximize(sum(x))
s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = 2
t0 = time.time(); st = s.Solve(md)
print("RESULT r-class", a, b, z, m, len(E), s.StatusName(st), s.ObjectiveValue(), s.BestObjectiveBound(), round(time.time()-t0,1))
