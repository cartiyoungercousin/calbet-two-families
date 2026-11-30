"""CP-SAT max PM family. usage: cpmax.py a b [time] [workers] [extra]
extra: 'allT' forces every PM edge to occur as a T (Hole-1 exact), 'bol' adds per-T Bollobas cut."""
import sys, json, time
from math import comb
from ortools.sat.python import cp_model
from pmlib import items, conflicts, f_ab, pm, valid_literal

a, b = int(sys.argv[1]), int(sys.argv[2])
tl = float(sys.argv[3]) if len(sys.argv) > 3 else 60
W = int(sys.argv[4]) if len(sys.argv) > 4 else 8
extra = sys.argv[5:] 
it = items(a, b); E = conflicts(a, b, it); m = len(it)
md = cp_model.CpModel()
x = [md.NewBoolVar(f"x{i}") for i in range(m)]
for i, j in E:
    md.AddBoolOr([x[i].Not(), x[j].Not()])
N = a + b - 1
if 'bol' in extra:
    for t in range(N // 2):
        md.Add(sum(x[i] for i in range(m) if it[i][2] == t) <= comb(a + b - 4, a - 2))
if 'allT' in extra:
    for t in range(N // 2):
        md.Add(sum(x[i] for i in range(m) if it[i][2] == t) >= 1)
for e in extra:
    if e.startswith('ge'):
        md.Add(sum(x) >= int(e[2:]))
md.Maximize(sum(x))
s = cp_model.CpSolver()
s.parameters.max_time_in_seconds = tl
s.parameters.num_workers = W
s.parameters.log_search_progress = True
s.parameters.log_to_stdout = True
t0 = time.time()
st = s.Solve(md)
fam = [(it[i][0], it[i][1]) for i in range(m) if s.Value(x[i])] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else []
res = dict(a=a, b=b, items=m, edges=len(E), f=f_ab(a, b), status=s.StatusName(st), obj=s.ObjectiveValue() if fam else None,
           bound=s.BestObjectiveBound(), time=round(time.time() - t0, 1), extra=extra, valid=valid_literal(fam) if fam else None,
           family=[[sorted(A), sorted(B)] for A, B in fam])
print(json.dumps({k: v for k, v in res.items() if k != 'family'}))
with open(f"logs/cpmax_{a}_{b}_{'_'.join(extra) or 'plain'}.json", "w") as fh:
    json.dump(res, fh)
