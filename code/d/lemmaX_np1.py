"""Lemma X' (general K with O' condition (a), top part in T_K-variables) on families with
|X| = n+1 and U = X.  K ranges over X - x (cond (a)) and X - P + dummy (P a T-pair).
Test-set options: any b-set Bh (inside X plus the dummy) with A_i & Bh = T_i; also the A side."""
import json, sys
from itertools import combinations
from multiprocessing import Pool
from common import *
from exchange import downset_bad, cond_a
from lemmaX import peel


def cert(items, K, Xd, a, b, Ts, U, side):
    m = len(items); inarcs = []
    def bad(W):
        return pc(W) <= 2 and (downset_bad(W, Ts, U) or (W & ~K) != 0)
    for i in range(m):
        A_i, B_i = items[i]; T = A_i & B_i
        sets = set()
        if side == "B":
            for C in combinations(elems(Xd & ~A_i), b - 2):
                Bh = T | bits(C)
                sets.add(frozenset(k for k in range(m) if k != i and bad(items[k][0] & Bh)))
        else:
            for S in combinations(elems(Xd & ~B_i), a - 2):
                Ah = T | bits(S)
                sets.add(frozenset(k for k in range(m) if k != i and bad(Ah & items[k][1])))
        inarcs.append(sorted(sets, key=len))
    return peel(m, None, inarcs)


def job(arg):
    name, a, b, items = arg
    n = a + b - 2; fam = Fam(items); X = fam.X(); U = fam.U(); Ts = fam.Tset()
    d = max(elems(X)) + 1; Xd = X | (1 << d)
    res = {"x": False, "dummy": False}
    for x in elems(X):
        K = X & ~(1 << x)
        if cond_a(items, K) and (cert(items, K, Xd, a, b, Ts, U, "B") or cert(items, K, Xd, a, b, Ts, U, "A")):
            res["x"] = True; break
    for P in Ts:
        K = (X & ~P) | (1 << d)
        if cond_a(items, K) and (cert(items, K, Xd, a, b, Ts, U, "B") or cert(items, K, Xd, a, b, Ts, U, "A")):
            res["dummy"] = True; break
    return (name.split("#")[0], res["x"], res["dummy"])


if __name__ == "__main__":
    fams = []
    for f in sys.argv[1:]:
        for t, l in enumerate(open(f)):
            r = json.loads(l)
            fams.append((f"{f.split('logs')[-1]}#{t}", r["a"], r["b"], [(bits(A), bits(B)) for A, B in r["family"]]))
    from collections import Counter
    c = Counter()
    with Pool(10) as P:
        for o in P.imap_unordered(job, fams, chunksize=5):
            c[o] += 1
    for k in sorted(c): print(k, c[k])
