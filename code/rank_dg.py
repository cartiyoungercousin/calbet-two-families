"""GF(2) rank of D_G : k-sets -> (k+2)-sets, e_S -> sum_{T in G, T&S=0} e_{S u T}.
Restricted case: |I| <= rank_F(D_G) for G = {T_i} (identity submatrix rows A_i, cols S_i).
Compare with g(n,k) = sum_j (-1)^j C(n,k-2j) = f(k+2, n-k)."""
from itertools import combinations
from math import comb
import random, sys

def rank2(rows):
    piv = {}
    r = 0
    for v in rows:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v; r += 1; break
    return r

def DG_rank(n, k, G):
    up = {U: idx for idx, U in enumerate(combinations(range(n), k + 2))}
    rows = []
    for S in combinations(range(n), k):
        s = set(S); v = 0
        for T in G:
            if not (s & set(T)):
                v |= 1 << up[tuple(sorted(s | set(T)))]
        rows.append(v)
    return rank2(rows)

def g(n, k):
    return sum((-1) ** j * comb(n, k - 2 * j) for j in range(k // 2 + 1))

if __name__ == "__main__":
    random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    for n, k in [(6, 2), (7, 2), (8, 2), (8, 3), (9, 3), (10, 4), (10, 3)]:
        E = list(combinations(range(n), 2))
        best = 0
        full = DG_rank(n, k, E)
        for t in range(60):
            p = random.random()
            G = [e for e in E if random.random() < p]
            r = DG_rank(n, k, G)
            best = max(best, r)
        print(n, k, "g =", g(n, k), "rank2(K_n) =", full, "max random G =", best, "C(n,k) =", comb(n, k), flush=True)
