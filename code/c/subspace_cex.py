"""Subspace analogue is FALSE: a=b=3, V=GF(p)^4, hyperplanes H_1..H_m with normals in general
position, sigma a fixed-point-free involution, A_i = H_i, B_i = H_sigma(i).  Then dim A_i = dim B_i = 3,
T_i = A_i & B_i has dim 2, A_i + B_j = V for all i != j with sigma(j) != i, and for all i != j and all k:
A_i & B_j is not contained in T_k.  |I| = m is unbounded (f(3,3) = 4).
Subspaces are stored by normal vectors: null(N1) <= null(N2) iff rowspace(N2) <= rowspace(N1)."""
import random, sys
p = 10007
def rank(rows):
    M = [list(r) for r in rows]; r = 0; cols = len(M[0]) if M else 0
    for c in range(cols):
        piv = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]; inv = pow(M[r][c], p - 2, p)
        M[r] = [x * inv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]; M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        r += 1
    return r
def contained(N1, N2):  # null(N1) subset of null(N2)
    return rank(N1 + N2) == rank(N1)
m = int(sys.argv[1]) if len(sys.argv) > 1 else 10
random.seed(1)
nrm = [[random.randrange(p) for _ in range(4)] for _ in range(m)]
from itertools import combinations
assert all(rank([nrm[a], nrm[b], nrm[c]]) == 3 for a, b, c in combinations(range(m), 3))
sig = [i ^ 1 for i in range(m)]  # pairs (0,1),(2,3),...
A = [[nrm[i]] for i in range(m)]; B = [[nrm[sig[i]]] for i in range(m)]
T = [A[i] + B[i] for i in range(m)]
ok = all(4 - rank(T[i]) == 2 for i in range(m))
bad = 0
for i in range(m):
    for j in range(m):
        if i == j: continue
        W = A[i] + B[j]
        for k in range(m):
            if contained(W, T[k]): bad += 1
print(f"m = {m}: dims ok = {ok}, violations = {bad}  (f(3,3) = 4)")
