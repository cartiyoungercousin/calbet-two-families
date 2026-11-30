"""J: end-to-end check of Theorem J4 (one-sided support) on H's three survivors.
For each survivor: K = U, the cyclic SCC blocks of D_K, the OSIT support found by osit.py; the block of
the literal meet matrix at the special point (g only on T_C, p_z supported on S, other outside point
generic) must be triangular with nonzero diagonal (order: z-carrying arcs removed); and the full
literal meet matrix with phi = (id on K, generic outside), F on T must have det != 0.
Usage: py e2e_survivors.py"""
import random
import numpy as np
from jlib import *
from osit import osit, formula_check
from osit2 import numcheck

rng = random.Random(21)
for nm, it in load_excess():
    if not nm.startswith("hsv"): continue
    I = Info(it); K = I.U
    comps = [c for c in sccs(I.m, I.DK(K)) if len(c) > 1]
    d, _ = N1det(I, K, rng)
    print(nm, "m", I.m, "K=U", el(K), "blocks", comps, "generic det N_K != 0:", bool(d))
    for C in comps:
        assert formula_check(I, K, C, rng)
        s = osit(I, K, C); z = s["z"]; other = [o for o in el(I.X & ~K) if o != z][0]
        # order: items with `other` in S first (remaining arcs carry `other`, from S-side to C-side)
        order = sorted(C, key=lambda i: 0 if (I.S[i] >> other) & 1 else 1)
        sol = dict(S={str(z): s["S"], str(other): el(K)}, order=order)
        ok = numcheck(I, K, C, sol, rng) or numcheck(I, K, C, sol, rng)
        print("   block", C, "z", z, "support", s["S"], "triangular + nonzero diagonal + det != 0:", ok)
