"""J section 4: the printed (4,6) family refuting Conjecture alpha.  Literal validity, K = U forced,
det N_U over many independent draws, generic Lemma N, and Lemma N1+ (free pairs added to F)."""
import random
from itertools import combinations
from r4lib import *
from jtools import regime_alpha_K

txt = "0258|124569 1238|013459 2458|012569 1258|023459 4568|012469 0279|035678 1379|012368 1369|123578 0379|012678"
items = [([int(c) for c in s.split("|")[0]], [int(c) for c in s.split("|")[1]]) for s in txt.split()]
fam = Fam(items)
rng = random.Random(7)
print("type", fam.a, fam.b, "m", fam.m, "N", fam.N, "n", fam.n, "|U|", len(fam.U), "valid", valid(fam))
print("T-pairs", sorted(sorted(t) for t in fam.Tset))
Ks = regime_alpha_K(fam)
print("regime-alpha K's:", [sorted(K) for K in Ks])
K = Ks[0]
zeros = 0
for _ in range(30):
    phi, F, g, p = NK_point(fam, K, rng)
    zeros += det(meet_literal(fam, phi, F)) == 0
print("det N_U = 0 in", zeros, "/ 30 independent draws")
# rank of N_U at a point
phi, F, g, p = NK_point(fam, K, rng)
print("rank N_U at a random point:", rank(meet_literal(fam, phi, F)), "of", fam.m)
gen_nz = 0
for _ in range(5):
    phi, F = generic_phiF(fam, rng)
    gen_nz += det(meet_literal(fam, phi, F)) != 0
print("generic Lemma N: det M != 0 in", gen_nz, "/ 5")
# N1+: F also on free pairs Q subset K: not a label A_i & B_j inside K, containing no singleton label in K
Kset = set(K)
labels = set()
single = set()
for i in range(fam.m):
    for j in range(fam.m):
        if i != j:
            W = fam.W(i, j)
            if W <= Kset:
                if len(W) == 2:
                    labels.add(W)
                if len(W) == 1:
                    single |= W
free = [frozenset(Q) for Q in combinations(sorted(K), 2)
        if frozenset(Q) not in labels and not (set(Q) & single) and frozenset(Q) not in fam.Tset]
print("free pairs in K:", len(free))
Ksr = sorted(K)
idx = {k: r for r, k in enumerate(Ksr)}
nz = 0
for _ in range(5):
    phi, F, g, p = NK_point(fam, K, rng)
    for Q in free:
        u, w = sorted(Q)
        v = rnd(rng)
        F[idx[u]][idx[w]] ^= v
        F[idx[w]][idx[u]] ^= v
    Nm = meet_literal(fam, phi, F)
    nz += det(Nm) != 0
    # validity-of-argument check: off-diagonal entries with W inside K vanish, diagonal unchanged
    for i in range(fam.m):
        for j in range(fam.m):
            if i != j and fam.W(i, j) <= Kset:
                assert Nm[i][j] == 0
print("N1+ (free pairs): det != 0 in", nz, "/ 5")

# J4 must fail on this family (det N_U == 0): search every certificate version
from jtools import *
blocks, arcs = cyclic_blocks(fam, K)
g, p = point(fam, K, rng)
_, _, typ, xy = split_formulas(fam, K, g, p)
print("cyclic blocks of D_U:", blocks, "types:", typ)
Ks = sorted(K)
cnt = {"one": 0, "tri": 0, "two": 0}
for C in blocks:
    bd = []
    for _ in range(5):
        Nd = NK(fam, K, *point(fam, K, rng))
        bd.append(det([[Nd[i][j] for j in C] for i in C]))
    print("  block", C, "generic block det zero in 5/5:", all(d == 0 for d in bd))
    c0 = dict(cnt)
    for z in xy:
        for r in range(1, 9):
            for Sig in combinations(Ks, r):
                Sig = frozenset(Sig)
                cnt["one"] += J4_cert_ok(fam, K, C, z, Sig, typ, xy, "one")
                cnt["tri"] += J4_cert_ok(fam, K, C, z, Sig, typ, xy, "tri")
    for r1 in range(1, 9):
        for Sx in combinations(Ks, r1):
            for r2 in range(1, 9):
                for Sy in combinations(Ks, r2):
                    cnt["two"] += J4_two_sided_ok(fam, K, C, frozenset(Sx), frozenset(Sy), typ, xy)
    print("    certificates on this block:", {k: cnt[k] - c0[k] for k in cnt})
print("J4 certificates found on the zero family (must be 0 on every zero block):", cnt)
