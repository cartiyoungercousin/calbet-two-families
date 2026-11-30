"""Exhaustive sanity check of Lemma R: rank_GF2(D_G: k-sets -> (k+2)-sets) <= g(n,k) for EVERY graph G on [n]."""
from itertools import combinations
from rank_dg import rank2, g
import sys
n, k = int(sys.argv[1]), int(sys.argv[2])
E = list(combinations(range(n), 2))
Ks = list(combinations(range(n), k))
up = {U: i for i, U in enumerate(combinations(range(n), k + 2))}
# per edge contribution vectors for each S
contrib = [[(1 << up[tuple(sorted(set(S) | set(T)))]) if not (set(S) & set(T)) else 0 for T in E] for S in Ks]
best = 0; hist = {}
for mask in range(1 << len(E)):
    rows = []
    for c in contrib:
        v = 0
        for t in range(len(E)):
            if mask >> t & 1:
                v ^= c[t]
        rows.append(v)
    r = rank2(rows); hist[r] = hist.get(r, 0) + 1
    best = max(best, r)
print(f"n={n} k={k} graphs={1<<len(E)} max rank={best} g={g(n,k)} OK={best <= g(n,k)}")
