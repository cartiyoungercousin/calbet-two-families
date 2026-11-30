"""Item 1/3: J4 on H's three survivors with J's stated certificates (K = U, z = 8, Sigma's)."""
import random
from r4lib import *
from jtools import *

rng = random.Random(77)
claims = {"sv#0": ([19, 20], 8, {0, 2}), "sv#1": ([20, 21], 8, {2, 4}), "sv#2": ([19, 20, 21], 8, {1, 6})}
for tag, nm, fam in load_cores():
    if tag not in claims:
        continue
    C_claim, z, Sig = claims[tag]
    K = frozenset(fam.U)
    print(tag, nm, "m", fam.m, "|U|", len(fam.U), "n", fam.n, "regime alpha:", len(K) == fam.n,
          "outside", sorted(set(fam.X) - K), "outside non-U:", not (set(fam.X) - K) & fam.U)
    blocks, arcs = cyclic_blocks(fam, K)
    print("  cyclic SCC blocks of D_U:", blocks, "claimed", [C_claim])
    J = J_items(fam, K)
    print("  J items:", J, {i: ("S" + str(sorted(fam.S[i] - K)), "C" + str(sorted(fam.C[i] - K))) for i in J})
    g, p = point(fam, K, rng)
    _, _, typ, xy = split_formulas(fam, K, g, p)
    for C in blocks:
        h1 = J4_cert_ok(fam, K, C, z, frozenset(Sig), typ, xy, "one")
        print("  block", C, "hypothesis (i)+(ii) with z=%d Sigma=%s:" % (z, sorted(Sig)), h1)
        for i in C:
            print("    R_%d & K =" % i, sorted(fam.R[i] & K), "meets Sigma:", bool(fam.R[i] & K & Sig))
        for (i, j), mons in z_arc_monomials(fam, K, C, z, typ, xy).items():
            print("    z-arc %d->%d monomial point sets:" % (i, j), [sorted(mo) for mo in mons])
        for rep in range(3):
            d, tri, dg = J4_special_det(fam, K, C, z, frozenset(Sig), rng)
            print("    special point: block det != 0:", d != 0, "triangular:", tri, "diag nonzero:", dg)
    nz = 0
    for _ in range(3):
        g, p = point(fam, K, rng)
        nz += det(NK(fam, K, g, p)) != 0
    print("  generic det N_U != 0:", nz, "/ 3")
