"""Check: for omega = e1e2+...+e_{2m-1}e_{2m} (rank 2m) in Lambda(GF(2)^n),
rank(omega ^ : Lambda^j -> Lambda^{j+2}) equals g(n,j) iff m >= j+1 (exactness below degree m).
Hence a 2-form of rank 2(k-1) already gives dim Lambda^k/(omega Lambda^{k-2}) = g(n,k)."""
from itertools import combinations
from math import comb
def g(n, k): return sum((-1) ** t * comb(n, k - 2 * t) for t in range(k // 2 + 1))
def rank_gf2(rows):
    rows = [r for r in rows if r]; r = 0; piv = {}
    for v in rows:
        while v:
            h = v.bit_length() - 1
            if h in piv: v ^= piv[h]
            else: piv[h] = v; r += 1; break
    return r
def omega_rank(n, m, j):
    tgt = {S: t for t, S in enumerate(combinations(range(n), j + 2))}
    rows = []
    for S in combinations(range(n), j):
        v = 0
        for t in range(m):
            P = {2 * t, 2 * t + 1}
            if P & set(S): continue
            v ^= 1 << tgt[tuple(sorted(set(S) | P))]
        rows.append(v)
    return rank_gf2(rows)
for n in range(6, 12):
    for j in range(0, 5):
        out = []
        for m in range(1, n // 2 + 1):
            out.append(omega_rank(n, m, j))
        print(f"n={n} j={j} g={g(n,j)} ranks by m=1..{n//2}: {out}")
