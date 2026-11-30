"""HiGHS MIP for the PM max (independent of CP-SAT). usage: mipmax.py a b time [allT] [cuts] [geK]"""
import sys, json, time
import numpy as np, highspy
from pmlib import items, conflicts, f_ab, valid_literal
from cuts import class_cuts

a, b = int(sys.argv[1]), int(sys.argv[2]); tl = float(sys.argv[3]); extra = sys.argv[4:]
it = items(a, b); m = len(it); N = a + b - 1
h = highspy.Highs()
h.setOptionValue("time_limit", tl); h.setOptionValue("threads", 1)
h.setOptionValue("mip_rel_gap", 0.0); h.setOptionValue("mip_abs_gap", 0.99)
inf = highspy.kHighsInf
for i in range(m):
    h.addVar(0, 1)
h.changeColsIntegrality(m, np.arange(m, dtype=np.int32), np.array([highspy.HighsVarType.kInteger] * m))
h.changeColsCost(m, np.arange(m, dtype=np.int32), -np.ones(m))
def row(idx, lo, hi):
    h.addRow(lo, hi, len(idx), np.array(idx, dtype=np.int32), np.ones(len(idx)))
for i, j in conflicts(a, b, it):
    row([i, j], -inf, 1)
if 'cuts' in extra:
    for cl, bd, _ in class_cuts(a, b, it):
        row(cl, -inf, bd)
if 'allT' in extra:
    for t in range(N // 2):
        row([i for i in range(m) if it[i][2] == t], 1, inf)
for e in extra:
    if e.startswith('ge'):
        row(list(range(m)), int(e[2:]), inf)
t0 = time.time(); h.run()
info = h.getInfo(); st = h.modelStatusToString(h.getModelStatus())
xs = h.getSolution().col_value
fam = [(it[i][0], it[i][1]) for i in range(m) if xs and xs[i] > 0.5]
res = dict(a=a, b=b, extra=extra, status=st, obj=-info.objective_function_value if fam else None,
           bound=-info.mip_dual_bound, nodes=info.mip_node_count, time=round(time.time() - t0, 1),
           valid=valid_literal(fam) if fam else None, family=[[sorted(A), sorted(B)] for A, B in fam])
print("RESULT", json.dumps({k: v for k, v in res.items() if k != 'family'}))
with open(f"logs/mipmax_{a}_{b}_{'_'.join(extra)}.json", "w") as fh:
    json.dump(res, fh)
