"""Rule test 'K0 = union of T-pairs'.  For a family, enumerate subsets S of calT whose union has
at most n points and is inclusion-maximal with that property; put K = union(S) plus dummy basis
vectors (fresh points in no set), so every point outside union(S) is generic.  Report for each
family: number of maximal S, number that give det N_K != 0.
Input: stored families (|U| > n) and jsonl files with 'family'.  Usage: py test_union.py out files..."""
import sys, json, random, glob
from itertools import combinations
from multiprocessing import Pool
from common import *


def maximal_unions(Ts, n):
    Ts = sorted(Ts)
    out = set()
    # DFS over subsets (calT is small); keep unions of size <= n that cannot be extended
    def rec(k, cur, un):
        ext = False
        for t in range(k, len(Ts)):
            nu = un | Ts[t]
            if pc(nu) <= n:
                ext = True
                rec(t + 1, cur + [t], nu)
        # maximal iff no pair (any index) can be added
        if all(pc(un | P) > n or (un | P) == un for P in Ts):
            out.add(un)
    rec(0, [], 0)
    return sorted(out)


def job(arg):
    name, a, b, items = arg
    n = a + b - 2; fam = Fam(items); X = fam.X(); Ts = fam.Tset()
    top = max(elems(X)) + 1
    unions = maximal_unions(Ts, n)
    ok = 0
    for un in unions:
        K = un
        for d in range(n - pc(un)): K |= 1 << (top + d)
        if detNK(items, K, hash((name, un)) & 0xffffff): ok += 1
    return dict(name=name, a=a, b=b, m=len(items), X=pc(X), U=pc(fam.U()), n=n, unions=len(unions), ok=ok)


if __name__ == "__main__":
    out = sys.argv[1]
    fams = []
    for f in sys.argv[2:]:
        if f == "stored":
            fams += [x for x in load_all() if pc(Fam(x[3]).X()) > x[1] + x[2] - 2]
            continue
        for t, l in enumerate(open(f)):
            r = json.loads(l)
            fams.append((f"{f.split('logs')[-1]}#{t}", r["a"], r["b"], [(bits(A), bits(B)) for A, B in r["family"]]))
    with Pool(10) as P, open(out, "w") as fo:
        for r in P.imap_unordered(job, fams, chunksize=10):
            fo.write(json.dumps(r) + "\n")
    R = [json.loads(l) for l in open(out)]
    print("families", len(R), "some union-K ok", sum(r["ok"] > 0 for r in R), "all union-K ok", sum(r["ok"] == r["unions"] for r in R))
    for r in R:
        if r["ok"] == 0: print("FAIL", r)
