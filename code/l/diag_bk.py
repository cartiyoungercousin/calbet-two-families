import sys, json, random
from cert2p import *
rng = random.Random(9)
path = sys.argv[1]; maxf = int(sys.argv[2])
cnt = 0
for l in open(path):
    r = json.loads(l)
    fam = Fam([(bm(A), bm(B)) for A, B in r["items"]])
    if any(blockkill(fam, K, rng)[0] for K, O in nsets(fam)):
        continue
    cnt += 1
    if cnt > maxf: break
    print("family m", fam.m, "T", r["T"])
    for K, O in nsets(fam):
        if NK_det(fam, K, rng) == 0: continue
        Om = bm(O)
        sup = generic_support(fam, K, rng)
        m = fam.m
        adj = [[j for j in range(m) if j != i and sup[i, j]] for i in range(m)]
        comps = [c for c in sccs(m, adj) if len(c) > 1]
        for C in comps:
            Cs = set(C)
            labs = set()
            for i in C:
                for j in adj[i]:
                    if j in Cs:
                        W = fam.items[i][0] & fam.items[j][1]
                        labs.add(tuple(el(W)))
            zx = {z: sorted(set(u for L in labs for u in L if z in L and u != z)) for z in O}
            print("  O", O, "block", len(C), "labels", len(labs), "Z sizes", {z: len(v) for z, v in zx.items()})
