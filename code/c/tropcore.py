"""Per-core success rates of the core-fold weighting (phi|_K = identity, F boosted on calT pairs
inside K, random noise elsewhere).  Usage: py tropcore.py trials file idx"""
import sys, json, random
from collections import Counter
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
import tropmeet
from scipy.optimize import linear_sum_assignment
trials = int(sys.argv[1]); d = json.load(open(sys.argv[2])); a, b = d["a"], d["b"]; n = a + b - 2
fam = (d["families"] if "families" in d else [dict(family=d["family"])])[int(sys.argv[3])]["family"]
P = [(frozenset(A), frozenset(B)) for A, B in fam]; m = len(P); X = sorted(set().union(*[A | B for A, B in P]))
U = set().union(*[A & B for A, B in P]); Tset = set(A & B for A, B in P)
rng = random.Random(3)
def trial(core, H, noise):
    core = list(core); rng.shuffle(core); rho = {x: r for r, x in enumerate(core)}
    c = {r: {x: (10.0 if rho.get(x) == r else 0.0) + noise * rng.random() for x in X} for r in range(n)}
    h = {(r, s): rng.random() * noise + (H if frozenset((core[r], core[s])) in Tset else 0) for r in range(n) for s in range(r + 1, n)}
    cache = {}; W = np.array([[tropmeet.entry(P[i][0], P[j][1], n, c, h, cache)[0] for j in range(m)] for i in range(m)])
    dsum = np.trace(W); r_, c_ = linear_sum_assignment(-W)
    if W[r_, c_].sum() > dsum + 1e-7: return "LOSES"
    for i in range(m):
        W2 = W.copy(); W2[i, i] = tropmeet.NEG; r2, c2 = linear_sum_assignment(-W2)
        if W2[r2, c2].sum() >= dsum - 1e-7: return "TIE"
    return "UNIQUE"
for core in sorted(set(A | B for A, B in P), key=sorted):
    res = Counter(trial(core, 3.0, 1e-2) for _ in range(trials))
    print(sorted(core), "outside:", sorted(set(X) - core), "U-missing:", sorted(U - core), dict(res), flush=True)
