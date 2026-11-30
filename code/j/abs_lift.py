"""J: lift the zero abstract blocks found by absblock.py to actual families on K + {x, y}
(x = n, y = n + 1) and test validity, det N_K for every n-set K containing U, and generic Lemma N.
Usage: py abs_lift.py LOG.out a b"""
import sys, json, random, ast
import numpy as np
from itertools import combinations
from jlib import *

log, a, b = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); n = a + b - 2; x, y = n, n + 1
rng = random.Random(5)
for line in open(log):
    if not line.startswith("ZERO"): continue
    parts = line.split(" ", 3)[3]
    # parse: Ts, cls0, cls1 as python literals
    s = "[" + parts.strip().replace("] [(", "], [(").replace(")] [", ")], [") + "]"
    Ts, c0, c1 = ast.literal_eval(s)
    items = [(bm(A + [x]), bm(B + [y])) for A, B in c0] + [(bm(A + [y]), bm(B + [x])) for A, B in c1]
    I = Info(items)
    print("family m", I.m, "valid", valid_literal(items), "|U|", pc(I.U), "T used", [el(P) for P in I.Tset])
    for ex in combinations(el(I.X & ~I.U & ((1 << n) - 1)), n - pc(I.U)):
        K = I.U | bm(ex)
        if pc(K) != n: continue
        zs = [N1det(I, K, rng, tries=1)[0] != 0 for _ in range(4)]
        print("   K", el(K), "det N_K != 0 in", sum(zs), "of 4 random draws")
    fam = R.Fam(items); nz = 0
    for _ in range(3):
        phi, F = R.generic_phiF(64, n, rng)
        nz += det(meet_literal(fam, phi[:, :I.N], F)) != 0
    print("   generic Lemma N det != 0 in", nz, "of 3 draws;  m =", I.m, " f =", f_ab(a, b))
    print("   items", [(el(A), el(B)) for A, B in items])
