"""Exact symbolic (GF(2)) computation of the T_K-top part of the meet matrix for a small family and
an n-set K: phi|_K = identity, phi(y) = symbolic column psi_y for y outside K, F supported on T_K
(symbolic F_c).  Prints the strongly connected blocks of the top-part support and, for 2x2 blocks,
the factorised diagonal product, cross product and their sum mod 2.
Usage: py block2.py file.json idx 'outside points comma-separated'"""
import sys, json, itertools
import sympy as sp
d = json.load(open(sys.argv[1])); a, b = d["a"], d["b"]; n = a + b - 2
fam = (d["families"] if "families" in d else [dict(family=d["family"])])[int(sys.argv[2])]["family"]
P = [(frozenset(A), frozenset(B)) for A, B in fam]; m = len(P)
X = sorted(set().union(*[A | B for A, B in P])); out = [int(t) for t in sys.argv[3].split(",")]
K = [x for x in X if x not in out]; pos = {x: r for r, x in enumerate(K)}
psi = {y: [sp.Symbol(f"p{K[r]}_{y}") for r in range(n)] for y in out}
vec = {x: ([1 if r == pos[x] else 0 for r in range(n)] if x in pos else psi[x]) for x in X}
TK = sorted([T for T in set(A & B for A, B in P) if T <= set(K)], key=sorted)
Fs = {T: sp.Symbol("F" + "".join(map(str, sorted(T)))) for T in TK}
def Fform(u, v):
    return sum(Fs[T] * (u[pos[min(T)]] * v[pos[max(T)]] + u[pos[max(T)]] * v[pos[min(T)]]) for T in TK)
def detZ(Z): return sp.Matrix([[vec[z][r] for z in Z] for r in range(n)]).det()
M = [[0] * m for _ in range(m)]
for i, (A, _) in enumerate(P):
    for j, (_, B) in enumerate(P):
        W = A & B
        if len(W) > 2: continue
        tot = 0
        for Q in itertools.combinations(sorted(A), 2):
            if not W <= set(Q): continue
            Z = sorted((A - set(Q)) | B)
            tot += Fform(vec[Q[0]], vec[Q[1]]) * detZ(Z)
        M[i][j] = sp.Poly(sp.expand(tot), *([*Fs.values()] + [s for y in out for s in psi[y]]), modulus=2) if tot != 0 else 0
nz = [[M[i][j] != 0 and not M[i][j].is_zero for j in range(m)] for i in range(m)]
print("support:", ["".join("x" if nz[i][j] else "." for j in range(m)) for i in range(m)])
# 2x2 blocks: pairs i<j with both cross entries nonzero
for i, j in itertools.combinations(range(m), 2):
    if nz[i][j] and nz[j][i]:
        dg = M[i][i] * M[j][j]; cr = M[i][j] * M[j][i]; s = dg + cr
        print(f"pair ({i},{j}): diag terms {len(dg.terms())}, cross terms {len(cr.terms())}, sum mod 2 terms {len(s.terms())}, zero={s.is_zero}")



tot = None
for perm in itertools.permutations(range(m)):
    if not all(nz[i][perm[i]] for i in range(m)): continue
    pr = M[0][perm[0]]
    for i in range(1, m): pr = pr * M[i][perm[i]]
    tot = pr if tot is None else tot + pr
print("permutations in top-part support:", sum(1 for perm in itertools.permutations(range(m)) if all(nz[i][perm[i]] for i in range(m))),
      "| top-part det mod 2 zero:", tot is None or tot.is_zero, "| terms:", 0 if tot is None else len(tot.terms()))
