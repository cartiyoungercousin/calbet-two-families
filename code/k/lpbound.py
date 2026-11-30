"""LP relaxation bound (HiGHS) with edge constraints and proven class cuts."""
import sys, time
import numpy as np, highspy
from scipy.sparse import csr_matrix
from pmlib import items, conflicts
from cuts import class_cuts

def lp(a, b, maxz=2, use_edges=True, extra_rows=()):
    it = items(a, b); m = len(it)
    rows = []; ub = []
    if use_edges:
        for i, j in conflicts(a, b, it):
            rows.append([i, j]); ub.append(1)
    for cl, bd, _ in class_cuts(a, b, it, maxz=maxz):
        rows.append(cl); ub.append(bd)
    for cl, bd in extra_rows:
        rows.append(cl); ub.append(bd)
    h = highspy.Highs(); h.setOptionValue("output_flag", False)
    inf = highspy.kHighsInf
    for i in range(m):
        h.addVar(0, 1)
    h.changeColsCost(m, np.arange(m, dtype=np.int32), -np.ones(m))
    for r, u in zip(rows, ub):
        h.addRow(-inf, u, len(r), np.array(r, dtype=np.int32), np.ones(len(r)))
    h.run()
    return -h.getInfo().objective_function_value, h.getSolution().col_value

if __name__ == "__main__":
    a, b = int(sys.argv[1]), int(sys.argv[2])
    t = time.time(); v, x = lp(a, b, int(sys.argv[3]) if len(sys.argv) > 3 else 2)
    print("LP", a, b, v, round(time.time() - t, 1))
