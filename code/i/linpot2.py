"""Like linpot.py but Psi(i) = pi(A_i) + tau(T_i) + sig(r_i) + rho(r_i, T_i)-free variants."""
import sys, random
import numpy as np
from scipy.optimize import linprog
from icommon import *
from collections import Counter, defaultdict


def lin_ok(s, mu, feats):
    Tl = sorted(s.Ts); ti = {T: k for k, T in enumerate(Tl)}
    nv = s.N + len(Tl) + s.N
    rows = []
    for e in mu:
        for (i, j) in s.lab.get(e, []):
            r = np.zeros(nv)
            for x in elems(s.T[j]): r[x] += 1
            r[s.arcs[(i, j)][1]] += 1
            for x in elems(e): r[x] -= 1
            r[s.r[j]] -= 1
            if "tau" in feats:
                r[s.N + ti[s.T[j]]] += 1; r[s.N + ti[s.T[i]]] -= 1
            if "sig" in feats:
                r[s.N + len(Tl) + s.r[j]] += 1; r[s.N + len(Tl) + s.r[i]] -= 1
            rows.append(-r)
    if not rows:
        return True
    res = linprog(np.zeros(nv), A_ub=np.array(rows), b_ub=-np.ones(len(rows)), bounds=[(None, None)] * nv, method="highs")
    return res.status == 0


fams = load_sat(); random.Random(0).shuffle(fams)
agg = defaultdict(Counter)
for name, items, a, b in fams[:int(sys.argv[1])]:
    s = S(items)
    if s.N > 10:
        continue
    mus = pms_avoiding(s.N, s.Ts)
    good = [mu for mu in mus if good_mu(s, mu)]
    k = (a, b); agg[k]["fams"] += 1; agg[k]["good"] += len(good)
    for feats in (("tau",), ("sig",), ("tau", "sig")):
        l = sum(lin_ok(s, mu, feats) for mu in good)
        agg[k]["+".join(feats)] += l; agg[k]["fam_" + "+".join(feats)] += l > 0
for k in agg:
    print(k, dict(agg[k]))
