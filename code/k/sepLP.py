"""LP with class cuts + iterative separation of Theorem-D vertex-cover cuts. usage: sepLP.py a b rounds"""
import sys, json, time
import numpy as np, highspy
from pmlib import items, conflicts, f_ab
from cuts import class_cuts
from d0cuts import hard_class, a_arcs, min_vc

a, b, rounds = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
it = items(a, b); m = len(it); N = a + b - 1; F = f_ab(a, b)
E = conflicts(a, b, it); Es = set(E)
def compat(i, j):
    return (min(i, j), max(i, j)) not in Es
h = highspy.Highs(); h.setOptionValue("output_flag", False); inf = highspy.kHighsInf
for i in range(m): h.addVar(0, 1)
h.changeColsCost(m, np.arange(m, dtype=np.int32), -np.ones(m))
def row(idx, hi):
    h.addRow(-inf, hi, len(idx), np.array(sorted(idx), dtype=np.int32), np.ones(len(idx)))
for i, j in E: row([i, j], 1)
for cl, bd, _ in class_cuts(a, b, it): row(cl, bd)
for t in range(N // 2): row([i for i in range(m) if it[i][2] != t], F)   # m - |Pi_P| <= f
pre = {}
for x in range(N):
    cl = hard_class(it, x)
    for w0 in range(N):
        if w0 in (x, x ^ 1): continue
        pre[(x, w0)] = a_arcs(it, compat, x, w0, cl)
print("arcs", sum(len(v) for v in pre.values()), flush=True)
added = []
for rd in range(rounds):
    h.run(); val = -h.getInfo().objective_function_value; xs = np.array(h.getSolution().col_value)
    tot = xs.sum(); nadd = 0
    for key, arcs in pre.items():
        v, R = min_vc(arcs, xs)
        if tot - v > F + 1e-6:
            row([i for i in range(m) if i not in R], F); nadd += 1; added.append((key, sorted(R)))
    print("round", rd, "LP", round(val, 4), "added", nadd, flush=True)
    if nadd == 0: break
json.dump(dict(a=a, b=b, lp=val, cuts=[[list(k), R] for k, R in added]), open(f"logs/sepLP_{a}_{b}.json", "w"))
