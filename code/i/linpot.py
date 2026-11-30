"""For good mu, is acyclicity certified by a linear point potential?  LP: pi in R^X with
pi(T_j)+pi(r_ij)-pi(e)-pi(r_j) >= 1 on every mu-arc (i,j) (label e).  Equivalent to: Phi(i)=pi(A_i)
strictly increases along mu-arcs."""
import sys, random
import numpy as np
from scipy.optimize import linprog
from icommon import *
from collections import Counter, defaultdict


def lin_ok(s, mu):
    rows = []
    for e in mu:
        for (i, j) in s.lab.get(e, []):
            r = np.zeros(s.N)
            for x in elems(s.T[j]): r[x] += 1
            r[s.arcs[(i, j)][1]] += 1
            for x in elems(e): r[x] -= 1
            r[s.r[j]] -= 1
            rows.append(-r)
    if not rows:
        return True
    res = linprog(np.zeros(s.N), A_ub=np.array(rows), b_ub=-np.ones(len(rows)), bounds=[(None, None)] * s.N, method="highs")
    return res.status == 0


fams = load_sat(); random.Random(0).shuffle(fams)
agg = defaultdict(Counter)
for name, items, a, b in fams[:int(sys.argv[1])]:
    s = S(items)
    if s.N > 10:
        continue
    mus = pms_avoiding(s.N, s.Ts)
    g = l = 0
    for mu in mus:
        if good_mu(s, mu):
            g += 1; l += lin_ok(s, mu)
    k = (a, b); agg[k]["fams"] += 1; agg[k]["good"] += g; agg[k]["lin"] += l; agg[k]["fam_with_lin"] += l > 0
for k in agg:
    print(k, dict(agg[k]))
