"""Control experiment: 'weak' families satisfying condition 2 only for k in {i, j}
(two Bollobas conditions).  Does the method's matrix M (meet form) detect the missing
triple condition (i.e. become singular) on weak families that are not valid?"""
import sys, random, json
from check import check
from meettest import meet_matrix
from gf import rank
a, b, N, reps, seed = map(int, sys.argv[1:6]); rng = random.Random(seed)
stats = {}
for r in range(reps):
    fam = []
    fails = 0
    while fails < 3000:
        X = list(range(N)); rng.shuffle(X)
        T = set(X[:2]); A = set(X[:a]); B = T | set(X[a:a + b - 2])
        ok = True
        for A2, B2 in fam:
            T2 = A2 & B2
            for W in (A & B2, A2 & B):
                if W <= T or W <= T2: ok = False; break
            if not ok: break
        if ok: fam.append((A, B)); fails = 0
        else: fails += 1
    famL = [(sorted(A), sorted(B)) for A, B in fam]
    valid = check(famL, a, b)[0]
    rk = rank(meet_matrix(famL, a, b, seed=r))
    key = (valid, rk == len(fam))
    stats[str(key)] = stats.get(str(key), 0) + 1
    print(json.dumps(dict(m=len(fam), valid=valid, rankM=rk, full=rk == len(fam))), flush=True)
print("summary (valid, full):", stats)
