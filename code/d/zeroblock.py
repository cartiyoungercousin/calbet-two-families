"""Find N1 counterexamples provable by hand: |X| = n+1, calT a perfect matching.  For K = X - x,
v = partner(x) is isolated in calT_K, so rows {i : v in A_i} and columns {j : v in B_j} of N_K
meet in a zero block; det N_K == 0 identically when #{i : v in T_i} > #{i : v not in Y_i}
(Frobenius-Koenig).  Report families where this holds for EVERY x."""
import json, glob, sys
from common import *
best = {}
for f in sorted(glob.glob("logs/pm_*.jsonl")):
    for t, l in enumerate(open(f)):
        r = json.loads(l); a, b = r["a"], r["b"]
        items = [(bits(A), bits(B)) for A, B in r["family"]]
        F = Fam(items); X = F.X(); Ts = F.Tset()
        partner = {}
        for P in Ts:
            u, v = elems(P); partner[u] = v; partner[v] = u
        dmin = 10 ** 9
        for x in elems(X):
            v = partner[x]
            R = sum(1 for A, B in items if A >> v & 1)
            C = sum(1 for A, B in items if B >> v & 1)
            dmin = min(dmin, R + C - len(items))
        if dmin >= 1:
            key = (a, b)
            if key not in best or len(items) > best[key][0]:
                best[key] = (len(items), f.replace("\\", "/").split("/")[-1], t, dmin)
for k in sorted(best): print(k, best[k])
