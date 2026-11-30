"""Which test sets does Lemma X' need?  Restrict the option set by a rule and re-run the peeling on
stored + generated families with |U| <= n (K ranges over n-sets containing U).
Rules: 'orig' (Bh_i = B_i only: Theorem O), 'fold' (Bh_i inside K), 'orig+fold', 'all'."""
import json, glob
from itertools import combinations
from multiprocessing import Pool
from common import *
from lemmaX import badW, peel


def opts(items, i, K, X, b, rule):
    A_i, B_i = items[i]; T = A_i & B_i
    for C in combinations(elems(X & ~A_i), b - 2):
        Bh = T | bits(C)
        inK = (Bh & ~K) == 0
        if rule == "orig" and Bh != B_i: continue
        if rule == "fold" and not inK: continue
        if rule == "orig+fold" and not (inK or Bh == B_i): continue
        if rule == "near" and pc(Bh & ~B_i) > 1: continue   # differs from B_i in at most one point
        yield Bh


def cert(items, K, X, b, Ts, U, rule):
    m = len(items); inarcs = []
    for i in range(m):
        sets = set()
        for Bh in opts(items, i, K, X, b, rule):
            sets.add(frozenset(k for k in range(m) if k != i and badW(items[k][0] & Bh, K, Ts, U)))
        inarcs.append(sorted(sets, key=len))
    return peel(m, None, inarcs)


RULES = ["orig", "fold", "orig+fold", "near", "all"]


def job(arg):
    name, a, b, items = arg
    n = a + b - 2; fam = Fam(items); X = fam.X(); U = fam.U(); Ts = fam.Tset()
    out = {}
    for rule in RULES:
        out[rule] = any(cert(items, U | bits(add), X, b, Ts, U, rule) for add in combinations(elems(X & ~U), n - pc(U)))
    return (a, pc(U) == n, tuple(out[r] for r in RULES))


if __name__ == "__main__":
    fams = [f for f in load_all() if pc(Fam(f[3]).X()) > f[1] + f[2] - 2 and pc(Fam(f[3]).U()) <= f[1] + f[2] - 2]
    for f in sorted(glob.glob("logs/hard_*.jsonl")):
        for t, l in enumerate(open(f)):
            r = json.loads(l)
            fams.append((f"{f}#{t}", r["a"], r["b"], [(bits(A), bits(B)) for A, B in r["family"]]))
    from collections import Counter
    c = Counter()
    with Pool(10) as P:
        for o in P.imap_unordered(job, fams, chunksize=20):
            c[o] += 1
    print("key: (a, |U|=n, certified by rules", RULES, ")")
    for k in sorted(c): print(k, c[k])
