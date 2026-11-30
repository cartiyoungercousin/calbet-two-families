"""Search for ANY weighting (c on phi entries, h on F entries) making the identity the unique
maximum-weight permutation of the tropical meet matrix W (see tropmeet.py).  Objective: margin =
trace(W) - best non-identity assignment value (computed by forbidding each diagonal cell).
Random restarts + coordinate perturbation hill climbing.  Usage: py tropsearch.py iters file.json [idx...]"""
import sys, json, random, itertools
import numpy as np
from scipy.optimize import linear_sum_assignment
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from tropmeet import entry, NEG

def margin(P, n, c, h):
    m = len(P); cache = {}
    W = np.array([[entry(P[i][0], P[j][1], n, c, h, cache)[0] for j in range(m)] for i in range(m)])
    d = float(np.trace(W)); best = NEG
    for i in range(m):
        W2 = W.copy(); W2[i, i] = NEG; r, cc = linear_sum_assignment(-W2); best = max(best, W2[r, cc].sum())
    return d - best

def search(fam, a, b, iters, rng):
    n = a + b - 2; P = [(frozenset(A), frozenset(B)) for A, B in fam]
    X = sorted(set().union(*[A | B for A, B in P]))
    best = (-1e18, None)
    for restart in range(3):
        c = {r: {x: rng.gauss(0, 1) for x in X} for r in range(n)}
        h = {(r, s): rng.gauss(0, 1) for r in range(n) for s in range(r + 1, n)}
        cur = margin(P, n, c, h); step = 1.0
        for it in range(iters):
            keys = [("c", r, x) for r in range(n) for x in X] + [("h",) + k for k in h]
            k = rng.choice(keys); dv = rng.gauss(0, step)
            if k[0] == "c": c[k[1]][k[2]] += dv
            else: h[k[1:]] += dv
            new = margin(P, n, c, h)
            if new >= cur: cur = new
            else:
                if k[0] == "c": c[k[1]][k[2]] -= dv
                else: h[k[1:]] -= dv
            if cur > 1e-6: return cur, restart, it
            if it % 200 == 199: step *= 0.7
        best = max(best, (cur, restart), key=lambda t: t[0])
    return best[0], None, None

if __name__ == "__main__":
    iters = int(sys.argv[1]); d = json.load(open(sys.argv[2])); a, b = d["a"], d["b"]
    fams = d["families"] if "families" in d else [dict(family=d["family"])]
    idxs = [int(t) for t in sys.argv[3:]] or range(len(fams)); rng = random.Random(2)
    for k in idxs:
        fam = fams[k]["family"]; used = len(set().union(*[set(A) | set(B) for A, B in fam]))
        mg, rs, it = search(fam, a, b, iters, rng)
        print(json.dumps(dict(file=sys.argv[2].replace("\\", "/").split("/")[-1], idx=k, m=len(fam), used=used, margin=round(float(mg), 4), success=bool(mg > 1e-6), restart=rs, it=it)), flush=True)
