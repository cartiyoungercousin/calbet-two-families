"""Agent H: computed check of the MD_k counting inequality
   sum_{p=0..k} C(k,p) phi(a-p, b-k+p) <= f(a,b),  phi = f on types >= (2,2), 0 otherwise,
for 2 <= a <= b <= 30 and 1 <= k <= a+b-4 (and f symmetric)."""
import os, sys
from math import comb
HH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HH, "..", "f"))
from fcommon import f_bound
F = {}
def phi(a, b):
    if a < 2 or b < 2: return 0
    if (a, b) not in F: F[(a, b)] = f_bound(min(a, b), max(a, b))
    return F[(a, b)]
bad = 0; cnt = 0; tight = 0
for a in range(2, 31):
    for b in range(a, 31):
        pass
        for k in range(1, a + b - 3):
            s = sum(comb(k, p) * phi(a - p, b - k + p) for p in range(k + 1))
            cnt += 1; bad += s > phi(a, b); tight += s == phi(a, b)
print("cases", cnt, "violations", bad, "equalities", tight)
print("k=2 examples:", [(a, b, f_bound(a, b), phi(a, b - 2) + 2 * phi(a - 1, b - 1) + phi(a - 2, b)) for a, b in [(5, 5), (5, 6), (5, 7), (6, 6)]])
