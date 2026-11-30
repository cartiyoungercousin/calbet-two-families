"""J: shape statistics of all excess cores, and Lemma N1 for every n-set K containing U (when |U| <= n).
Usage: py stats.py OUT.jsonl"""
import sys, json, random, time
from itertools import combinations
from jlib import *

out = open(sys.argv[1], "w")
rng = random.Random(1)
from collections import Counter
agg = Counter()
for name, it in load_excess():
    I = Info(it)
    if not valid_literal(it):
        print("INVALID", name); continue
    rec = dict(name=name, a=I.a, b=I.b, m=I.m, e=I.e, U=pc(I.U), nonU=I.N - pc(I.U), pmU=I.is_pm_of_U(),
               nT=len(I.Tset))
    if pc(I.U) <= I.n:
        rest = el(I.X & ~I.U); Ks = []
        for extra in combinations(rest, I.n - pc(I.U)):
            K = I.U | bm(extra)
            arcs = I.DK(K); comps = [c for c in sccs(I.m, arcs) if len(c) > 1]
            d, _ = N1det(I, K, rng)
            Ks.append(dict(K=el(K), cyc=[len(c) for c in comps], n1=bool(d)))
        rec["KU"] = Ks
        rec["allKU_n1"] = all(k["n1"] for k in Ks); rec["someKU_n1"] = any(k["n1"] for k in Ks)
        rec["someKU_acyc"] = any(not k["cyc"] for k in Ks)
    out.write(json.dumps(rec) + "\n"); out.flush()
    key = (rec["e"], rec["U"] <= I.n, rec.get("allKU_n1"), rec.get("someKU_n1"), rec.get("someKU_acyc"))
    agg[key] += 1
for k, v in sorted(agg.items(), key=str):
    print("(e, |U|<=n, allK>=U N1, someK>=U N1, someK>=U acyclic)", k, v)
