"""J: Lemma N1 over all n-sets K for the excess cores with |U| > n (regime beta).
For each K record: outside points (and whether they are T-points), O'(a) condition, D_K cyclic?,
det N_K != 0 (random GF(2^16), 3 tries).  Usage: py n1beta.py OUT.jsonl"""
import sys, json, random
from itertools import combinations
from jlib import *


def oprime_a(I, K):
    TK = [P for P in I.Tset if P & ~K == 0]
    UK = 0
    for P in TK: UK |= P
    for T in I.T:
        if T & ~K == 0: continue
        if T & K == 0:
            if not TK: return False
            continue
        v = T & K
        if not (v & UK): return False
    return True


if __name__ == "__main__":
    rng = random.Random(3); out = open(sys.argv[1], "w")
    from collections import Counter
    agg = Counter()
    for name, it in load_excess():
        I = Info(it)
        if pc(I.U) <= I.n: continue
        res = []
        for Kl in combinations(el(I.X), I.n):
            K = bm(Kl)
            if not any(P & ~K == 0 for P in I.Tset): continue
            arcs = I.DK(K); cyc = [c for c in sccs(I.m, arcs) if len(c) > 1]
            d, _ = N1det(I, K, rng, tries=3)
            O = el(I.X & ~K)
            res.append(dict(O=O, OinU=[bool((I.U >> x) & 1) for x in O], a=oprime_a(I, K),
                            cyc=max([len(c) for c in cyc], default=0), n1=bool(d)))
        nK = len(res); ok = sum(r["n1"] for r in res)
        rec = dict(name=name, m=I.m, e=I.e, U=pc(I.U), nK=nK, n1ok=ok,
                   n1ok_a=sum(r["n1"] for r in res if r["a"]), n_a=sum(r["a"] for r in res),
                   acyc_a=sum(1 for r in res if r["a"] and r["cyc"] == 0), K=res)
        out.write(json.dumps(rec) + "\n"); out.flush()
        agg[(ok > 0, rec["acyc_a"] > 0)] += 1
        print(name, I.m, "K:", nK, "N1 ok:", ok, "O'(a):", rec["n_a"], "N1 ok & (a):", rec["n1ok_a"],
              "acyclic&(a):", rec["acyc_a"], flush=True)
    print("(some K N1, some O' K):", dict(agg))
