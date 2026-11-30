"""CP-SAT max PM family with proven class cuts. usage: cpmax2.py a b time workers [allT] [geK] [maxz=2] [tag=..]"""
import sys, json, time
from ortools.sat.python import cp_model
from pmlib import items, conflicts, f_ab, valid_literal
from cuts import class_cuts

a, b = int(sys.argv[1]), int(sys.argv[2])
tl = float(sys.argv[3]); W = int(sys.argv[4]); extra = sys.argv[5:]
opt = dict(e.split('=') for e in extra if '=' in e)
it = items(a, b); E = conflicts(a, b, it); m = len(it)
md = cp_model.CpModel()
x = [md.NewBoolVar(f"x{i}") for i in range(m)]
for i, j in E:
    md.AddBoolOr([x[i].Not(), x[j].Not()])
cuts = class_cuts(a, b, it, maxz=int(opt.get('maxz', 2)))
for cl, bd, _ in cuts:
    md.Add(sum(x[i] for i in cl) <= bd)
N = a + b - 1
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
ok = st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
fam = [(it[i][0], it[i][1]) for i in range(m) if s.Value(x[i])] if ok else []
res = dict(a=a, b=b, items=m, edges=len(E), ncuts=len(cuts), f=f_ab(a, b), status=s.StatusName(st),
           obj=s.ObjectiveValue() if ok else None, bound=s.BestObjectiveBound(), time=round(time.time() - t0, 1),
           extra=extra, valid=valid_literal(fam) if fam else None, family=[[sorted(A), sorted(B)] for A, B in fam])
print("RESULT", json.dumps({k: v for k, v in res.items() if k != 'family'}))
with open(f"logs/cpmax2_{a}_{b}_{opt.get('tag','run')}.json", "w") as fh:
    json.dump(res, fh)
