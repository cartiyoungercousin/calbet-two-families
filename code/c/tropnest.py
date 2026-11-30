"""Nested (lexicographic) weightings for the meet form, structured part fully explicit:
  core K = some Y_i0, phi|_K = identity (weight BIG on home entries);
  F_pq boosted by H for pq in calT inside K;
  outside point x (in a fixed order x_1, x_2, ...) 'pretends' to be sigma(x) in K: weight s_t at
  its own scale s_1 >> s_2 >> ... on phi_{sigma(x)}(x);
  generic noise 1e-9 everywhere (only breaks exact ties between distinct monomials).
A configuration is ROBUST if the identity is the unique max for every noise draw tried.
For families with exactly one or two outside points per core, all cores and all sigma are tried.
Usage: py tropnest.py draws maxout file.json ..."""
import sys, json, random, itertools
import numpy as np
from collections import Counter
from scipy.optimize import linear_sum_assignment
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from tropmeet import entry, NEG

def verdict(P, n, c, h):
    m = len(P); cache = {}
    W = np.array([[entry(P[i][0], P[j][1], n, c, h, cache)[0] for j in range(m)] for i in range(m)])
    d = float(np.trace(W)); r, cc = linear_sum_assignment(-W)
    if W[r, cc].sum() > d + 1e-12 * max(1, abs(d)) + 1e-13: return "LOSES"
    for i in range(m):
        W2 = W.copy(); W2[i, i] = NEG; r2, c2 = linear_sum_assignment(-W2)
        if W2[r2, c2].sum() >= d - 1e-13: return "TIE"
    return "UNIQUE"

def config(P, n, X, core, sigma, order, Hlev, rng):
    rho = {x: r for r, x in enumerate(core)}
    BIG = 1e6; H = 1e3 if Hlev == "above" else 1e-3
    sc = {x: (10.0 ** (-t)) for t, x in enumerate(order)}  # 1, 0.1, ...
    c = {r: {} for r in range(n)}
    for r in range(n):
        for x in X:
            if x in rho: v = BIG if rho[x] == r else 0.0
            else: v = sc[x] if rho[sigma[x]] == r else 0.0
            c[r][x] = v + 1e-9 * rng.random()
    Tset = set(A & B for A, B in P)
    h = {(r, s): 1e-9 * rng.random() + (H if frozenset((core[r], core[s])) in Tset else 0.0) for r in range(n) for s in range(r + 1, n)}
    return c, h

if __name__ == "__main__":
    draws, maxout = int(sys.argv[1]), int(sys.argv[2]); rng = random.Random(8)
    for fn in sys.argv[3:]:
        d = json.load(open(fn)); a, b = d["a"], d["b"]; n = a + b - 2
        for k, ent in enumerate(d["families"] if "families" in d else [dict(family=d["family"])]):
            P = [(frozenset(A), frozenset(B)) for A, B in ent["family"]]; X = sorted(set().union(*[A | B for A, B in P]))
            if len(X) <= n or len(X) - n > maxout: continue
            cores = sorted(set(A | B for A, B in P), key=sorted)
            res = []
            for core in cores:
                out = [x for x in X if x not in core]; core = sorted(core)
                for Hlev in ("above", "below"):
                    for sig in itertools.product(core, repeat=len(out)):
                        sigma = dict(zip(out, sig))
                        for order in itertools.permutations(out):
                            vs = Counter(verdict(P, n, X, *config(P, n, X, core, sigma, list(order), Hlev, rng)[:0], *config(P, n, X, core, sigma, list(order), Hlev, rng)) if False else verdict(P, n, *config(P, n, X, core, sigma, list(order), Hlev, rng)) for _ in range(draws))
                            res.append(dict(core=core, out=out, sigma=sig, order=list(order), H=Hlev, robust=vs["UNIQUE"] == draws, any=vs["UNIQUE"] > 0))
            nrob = sum(r["robust"] for r in res)
            print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=k, m=len(P), used=len(X), configs=len(res), robust=nrob,
                                  robust_list=[(r["core"], r["sigma"], r["order"], r["H"]) for r in res if r["robust"]][:40])), flush=True)
