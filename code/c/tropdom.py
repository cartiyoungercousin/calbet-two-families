"""Find 2-cycles (i j) with W_ij + W_ji >= W_ii + W_jj for MANY random weightings (domination
candidates), and print the sets involved.  Usage: py tropdom.py trials file.json idx"""
import sys, json, random, itertools
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from tropmeet import entry, NEG
trials = int(sys.argv[1]); d = json.load(open(sys.argv[2])); a, b = d["a"], d["b"]; n = a + b - 2
fams = d["families"] if "families" in d else [dict(family=d["family"])]
fam = fams[int(sys.argv[3])]["family"]; P = [(frozenset(A), frozenset(B)) for A, B in fam]; m = len(P)
X = sorted(set().union(*[A | B for A, B in P])); rng = random.Random(4)
cnt = {}
for t in range(trials):
    c = {r: {x: rng.gauss(0, 1) for x in X} for r in range(n)}
    h = {(r, s): rng.gauss(0, 1) for r in range(n) for s in range(r + 1, n)}
    cache = {}
    W = np.array([[entry(P[i][0], P[j][1], n, c, h, cache)[0] for j in range(m)] for i in range(m)])
    for i, j in itertools.combinations(range(m), 2):
        if W[i, j] + W[j, i] >= W[i, i] + W[j, j] - 1e-9: cnt[i, j] = cnt.get((i, j), 0) + 1
for (i, j), k in sorted(cnt.items(), key=lambda t: -t[1])[:6]:
    A1, B1 = P[i]; A2, B2 = P[j]
    print(f"pair {i},{j}: dominates in {k}/{trials} | S{i}={sorted(A1-B1)} T{i}={sorted(A1&B1)} C{i}={sorted(B1-A1)} | S{j}={sorted(A2-B2)} T{j}={sorted(A2&B2)} C{j}={sorted(B2-A2)} | A{i}&B{j}={sorted(A1&B2)} A{j}&B{i}={sorted(A2&B1)}")
