import sys, json, random
from cert2p import *
rng = random.Random(9)
recs = [json.loads(l) for l in open(sys.argv[1])]
bad = [r for r in recs if not r["bk_good"]][:int(sys.argv[2])]
for r in bad:
    fam = Fam([(bm(A), bm(B)) for A, B in r["items"]])
    print("m", fam.m, "T", r["T"])
    for K, O in nsets(fam):
        if NK_det(fam, K, rng) == 0: continue
        Om = bm(O)
        sup = generic_support(fam, K, rng)
        m = fam.m
        adj = [[j for j in range(m) if j != i and sup[i, j]] for i in range(m)]
        allc = sccs(m, adj)
        comps = [c for c in allc if len(c) > 1]
        info = []
        for C in comps:
            Cs = set(C); labs = {}
            for i in C:
                for j in adj[i]:
                    if j in Cs:
                        W = fam.items[i][0] & fam.items[j][1]
                        labs.setdefault(tuple(el(W)), 0); labs[tuple(el(W))] += 1
            pairlabs = [L for L in labs if all((Om >> u) & 1 for u in L)]
            sing = [L for L in labs if len(L) == 1]
            info.append((len(C), len(labs), len(pairlabs), len(sing)))
        print("  O", O, "blocks(size,#labels,#O-pair labels,#singletons)", info)
