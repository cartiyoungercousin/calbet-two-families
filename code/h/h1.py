"""Agent H: Theorem H1 (outside-order form of Theorem O; generalises Corollary O1).
Hypothesis: an n-set K containing U and a linear order on X\K with  C_j\K  <  S_j\K  for every item j.
Also reports plain Theorem O acyclicity of D_K for K containing U (whole family)."""
import os, sys, json
from itertools import combinations
HH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HH, "..", "f"))
from fcommon import *
from okstruct import acyc
from collections import Counter


def h1(items, n):
    X = X_of(items); U = U_of(items)
    if pc(U) > n: return None, False
    rest = elems(X & ~U); anyO = False
    for add in combinations(rest, n - pc(U)):
        K = U | bits(add); O = elems(X & ~K); idx = {x: t for t, x in enumerate(O)}
        E = set()
        for A, B in items:
            for c in elems(B & ~A & ~K):
                for s in elems(A & ~B & ~K):
                    E.add((idx[c], idx[s]))
        if acyc(len(O), E): return K, True
        m = len(items)
        D = [(i, j) for i in range(m) for j in range(m) if i != j and pc(items[i][0] & items[j][1]) <= 2
             and (items[i][0] & items[j][1]) & ~K]
        anyO |= acyc(m, D)
    return None, anyO


if __name__ == "__main__":
    agg = Counter()
    for l in open(sys.argv[1]):
        c = json.loads(l)
        if "items" not in c: continue
        it = [(bits(A), bits(B)) for A, B in c["items"]]
        it, a, b = norm_type(it, c["a"], c["b"]); n = a + b - 2
        X = X_of(it); U = U_of(it)
        K, o = h1(it, n)
        agg[("U=X" if U == X else "nonU=%d" % pc(X & ~U), "e=%d" % (pc(X) - n), "|U|<=n" if pc(U) <= n else "|U|>n",
             "H1" if K is not None else ("O(K>=U)" if o else "-"))] += 1
    for k, v in sorted(agg.items()): print(k, v)
