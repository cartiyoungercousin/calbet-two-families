"""max over strong-PM-valid families of sum_i w(i), w(i) = |S_i ∩ ZS| + |C_i ∩ ZC| (+ optional T/r weights).
usage: zmax.py a b ZS ZC time workers"""
import sys, json, time
from ortools.sat.python import cp_model
from pmlib import items, conflicts
from cuts import class_cuts
a, b = int(sys.argv[1]), int(sys.argv[2])
ZS = set() if sys.argv[3] == '-' else set(map(int, sys.argv[3].split(',')))
ZC = set() if sys.argv[4] == '-' else set(map(int, sys.argv[4].split(',')))
tl, W = float(sys.argv[5]), int(sys.argv[6])
allit = items(a, b)
w = [len((A - B) & ZS) + len((B - A) & ZC) for A, B, t, r in allit]
it = [allit[i] for i in range(len(allit)) if w[i] > 0]; w = [x for x in w if x > 0]
E = conflicts(a, b, it); m = len(it)
md = cp_model.CpModel(); x = [md.NewBoolVar("") for i in range(m)]
for i, j in E:
    md.AddBoolOr([x[i].Not(), x[j].Not()])
for cl, bd, _ in class_cuts(a, b, it):
    md.Add(sum(x[i] for i in cl) <= bd)
md.Maximize(sum(w[i] * x[i] for i in range(m)))
s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = W
t0 = time.time(); st = s.Solve(md)
print("RESULT", json.dumps(dict(ZS=sorted(ZS), ZC=sorted(ZC), items=m, status=s.StatusName(st), obj=s.ObjectiveValue(), bound=s.BestObjectiveBound(), time=round(time.time()-t0,1))))
