"""Test 'Lemma N1': for an n-set K containing U, put phi|_K = standard basis, phi(y) random for
y outside K, and F = sum_{P in calT} lam_P e_P^* (lam random), all over GF(2^16).  Then det M is
the calT-top part of the generic det M, so full rank => Lemma N.  Reports, per non-restricted
family, whether |U| <= n and whether some K gives full rank (all K tried, 2 random draws each)."""
import sys, json, itertools, random
from collections import Counter
import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from gf import mul, rnd, rank, det

def meet_special(P, n, K, rng_seed):
    random.seed(rng_seed)
    Ks = sorted(K); pos = {x: r for r, x in enumerate(Ks)}
    X = sorted(set().union(*[A | B for A, B in P]))
    phi = {x: ([1 if r == pos[x] else 0 for r in range(n)] if x in pos else [rnd() for _ in range(n)]) for x in X}
    Tset = sorted(set(A & B for A, B in P), key=sorted)
    lam = {T: rnd() for T in Tset}
    def F(u, v):  # F = sum lam_P e_p^* ^ e_q^*, P = {p,q} subset K
        tot = 0
        for T in Tset:
            p, q = sorted(T); a, b = pos[p], pos[q]
            t = mul(u[a], v[b]) ^ mul(u[b], v[a])
            if t: tot ^= mul(lam[T], t)
        return tot
    m = len(P); M = [[0] * m for _ in range(m)]
    for i, (A, _) in enumerate(P):
        for j, (_, B) in enumerate(P):
            if len(A & B) >= 3: continue
            tot = 0
            for Q in itertools.combinations(sorted(A), 2):
                if not (A & B) <= set(Q): continue
                Z = sorted((A - set(Q)) | B)
                d = det([[phi[z][r] for z in Z] for r in range(n)])
                if d: tot ^= mul(d, F(phi[Q[0]], phi[Q[1]]))
            M[i][j] = tot
    return M

if __name__ == "__main__":
    tot = Counter(); out = []
    for fn in sys.argv[1:]:
        d = json.load(open(fn)); a, b = d["a"], d["b"]; n = a + b - 2
        for k, ent in enumerate(d["families"] if "families" in d else [dict(family=d["family"])]):
            P = [(frozenset(A), frozenset(B)) for A, B in ent["family"]]; m = len(P)
            X = set().union(*[A | B for A, B in P]); U = set().union(*[A & B for A, B in P])
            if len(X) <= n: continue
            if len(U) > n: tot["U>n"] += 1; print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=k, m=m, U=len(U), res="U>n"))); continue
            best = 0; goodK = 0; nK = 0
            for add in itertools.combinations(sorted(X - U), n - len(U)):
                K = U | set(add); nK += 1
                r = max(rank(meet_special(P, n, K, s)) for s in range(2))
                best = max(best, r); goodK += (r == m)
            tot["full_some_K" if goodK else "never_full"] += 1
            print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=k, m=m, used=len(X), U=len(U), Ks=nK, goodK=goodK, best=best)), flush=True)
    print("TOTAL", dict(tot), flush=True)
