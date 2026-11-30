r"""Unique-leading-term test for the meet-form matrix
   M_ij = sum_{Q subset A_i, |Q|=2, Q >= A_i&B_j} F(phi Q) det phi((A_i\Q) u B_j)    (char 2).
Parameters: phi_r(x) (r in [n], x in X) with weight c[r][x];  F_rs (r<s) with weight h[r,s].
A term of M_ij is  F_rs * phi_r(u) phi_s(v) * prod_{z in Z} phi_{beta(z)}(z), Q = {u,v}, Z = (A_i\Q) u B_j,
beta: Z -> [n] a bijection.  With generic real weights, W_ij := max term weight of M_ij (its leading
monomial is unique unless identical monomials tie; we detect that).  If the identity is the UNIQUE
maximum-weight permutation for W, then the leading form of det M is prod_i lead(M_ii) != 0, so det M != 0
(Lemma N) for that family.
Usage: py tropmeet.py mode trials file.json ...   mode in {rand, diag, udiag}"""
import sys, json, random, itertools
import numpy as np
from scipy.optimize import linear_sum_assignment
from collections import Counter

NEG = -1e18

def assign(Z, c):
    """max-weight bijection Z -> rows; returns (value, tuple of (row, elem))."""
    sub = np.array([[c[r][z] for z in Z] for r in range(len(Z))])
    ri, ci = linear_sum_assignment(-sub)
    return float(sub[ri, ci].sum()), tuple(sorted((int(r), Z[k]) for r, k in zip(ri, ci)))

def entry(Ai, Bj, n, c, h, cache):
    W = Ai & Bj
    if len(W) >= 3: return NEG, None
    best = NEG; mons = Counter()
    for Q in itertools.combinations(sorted(Ai), 2):
        if not W <= set(Q): continue
        Z = tuple(sorted((Ai - set(Q)) | Bj))
        if Z not in cache: cache[Z] = assign(Z, c)
        az, pairs = cache[Z]
        u, v = Q
        for r in range(n):
            for s in range(n):
                if r == s: continue
                wt = h[min(r, s), max(r, s)] + c[r][u] + c[s][v] + az
                if wt > best + 1e-9:
                    best = wt; mons = Counter()
                if abs(wt - best) <= 1e-9:
                    mon = (min(r, s), max(r, s), tuple(sorted(pairs + ((r, u), (s, v)))))
                    mons[mon] += 1
    odd = [mn for mn, k in mons.items() if k % 2]
    return best, (len(mons), len(odd))

def run(fam, a, b, mode, rng):
    n = a + b - 2
    P = [(frozenset(A), frozenset(B)) for A, B in fam]; m = len(P)
    X = sorted(set().union(*[A | B for A, B in P]))
    pos = {x: rng.random() for x in X}
    if mode == "rand":
        c = {r: {x: rng.random() for x in X} for r in range(n)}
    elif mode == "diag":
        c = {r: {x: r * pos[x] + 1e-3 * rng.random() for x in X} for r in range(n)}
    elif mode == "udiag":  # T-points pushed to the top rows
        U = set().union(*[A & B for A, B in P])
        c = {r: {x: r * (pos[x] + (2 if x in U else 0)) + 1e-3 * rng.random() for x in X} for r in range(n)}
    h = {(r, s): rng.random() for r in range(n) for s in range(r + 1, n)}
    if mode.startswith("fold"):
        # core = most frequent Y_i; bijection core -> rows; outside points get only noise
        cnt = Counter(frozenset(A | B) for A, B in P)
        core = sorted(cnt.most_common(1)[0][0]) if mode == "fold" else sorted(rng.choice(list(cnt)))
        rng.shuffle(core); rho = {x: r for r, x in enumerate(core)}
        BIG, H = 10.0, (0.0 if mode == "foldnoH" else 3.0)
        c = {r: {x: (BIG if rho.get(x) == r else 0.0) + 1e-2 * rng.random() for x in X} for r in range(n)}
        Tset = set(A & B for A, B in P)
        for (r, s_) in h:
            if frozenset((core[r], core[s_])) in Tset: h[r, s_] += H
    cache = {}
    W = np.full((m, m), NEG); bad_entry = 0
    for i in range(m):
        for j in range(m):
            w, info = entry(P[i][0], P[j][1], n, c, h, cache)
            W[i, j] = w
            if info and info[1] != 1 and info[0] > 0: bad_entry += (i == j) * 1000 + 1
    if bad_entry >= 1000: return "DIAGBAD", bad_entry
    ri, ci = linear_sum_assignment(-W)
    opt = W[ri, ci].sum(); dsum = float(np.trace(W))
    if opt > dsum + 1e-7: return "LOSES", bad_entry
    for i in range(m):  # uniqueness of the identity optimum
        W2 = W.copy(); W2[i, i] = NEG
        r2, c2 = linear_sum_assignment(-W2)
        if W2[r2, c2].sum() >= dsum - 1e-7: return "TIE", bad_entry
    return "UNIQUE", bad_entry

if __name__ == "__main__":
    mode, trials = sys.argv[1], int(sys.argv[2]); rng = random.Random(1); tot = Counter()
    for fn in sys.argv[3:]:
        d = json.load(open(fn)); a, b = d["a"], d["b"]
        for k, ent in enumerate(d["families"] if "families" in d else [dict(family=d["family"])]):
            fam = ent["family"]; used = len(set().union(*[set(A) | set(B) for A, B in fam]))
            res = Counter(); be = 0
            for t in range(trials):
                r, bad = run(fam, a, b, mode, rng); res[r] += 1; be += bad
            tot["fam_with_unique" if res["UNIQUE"] else "fam_none"] += 1
            print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=k, m=len(fam), used=used, mode=mode, **res, bad_entries=be)), flush=True)
    print("TOTAL", mode, dict(tot), flush=True)
