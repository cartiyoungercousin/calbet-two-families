import sys, json, random
from cert2p import *
rng = random.Random(3)
path, ln = sys.argv[1], int(sys.argv[2])
r = [json.loads(l) for l in open(path)][ln]
fam = Fam([(bm(A), bm(B)) for A, B in r["items"]])
print("m", fam.m, "T", r["T"])
for K, O in nsets(fam):
    sup = generic_support(fam, K, rng)
    m = fam.m
    adj = [[j for j in range(m) if j != i and sup[i, j]] for i in range(m)]
    comps = [c for c in sccs(m, adj) if len(c) > 1]
    if NK_det(fam, K, rng) == 0: continue
    ok, nb, nf = blockkill(fam, K, rng)
    print("O", O, "blocks", sorted(len(c) for c in comps), "blockkill", ok, nf)
