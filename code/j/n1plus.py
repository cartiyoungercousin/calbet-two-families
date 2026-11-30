"""J: Lemma N1+ (free pairs).  F supported on T_K plus the free pairs inside K: pairs Q subset K that
are not a label A_i & B_j (i != j) and contain no singleton label {w} subset K.  Off-diagonal entries
with A_i & B_j inside K still vanish, the diagonal is unchanged; outside-point arcs may change.
Functions + main: test the zero abstract blocks lifted by abs_lift.py logic, given a LOG of ZERO lines."""
import sys, random, ast
from itertools import combinations
import numpy as np
from jlib import *


def free_pairs(I, K):
    labels = set(); singles = 0
    for i, (Ai, _) in enumerate(I.items):
        for j, (_, Bj) in enumerate(I.items):
            if i != j:
                W = Ai & Bj
                if W & ~K == 0:
                    if pc(W) == 2: labels.add(W)
                    if pc(W) == 1: singles |= W
    out = []
    for Q in combinations(el(K), 2):
        Qb = bm(Q)
        if Qb in I.Tset or Qb in labels or (Qb & singles): continue
        out.append(Qb)
    return out


def n1plus_det(I, K, rng, tries=3):
    sup = [P for P in I.Tset if P & ~K == 0] + free_pairs(I, K)
    for _ in range(tries):
        phi, pos = phiK(I, K, rng)
        F = F_on(I, K, pos, rng, support=sup)
        M = meet_literal(R.Fam(I.items), phi, F)
        d = det(M)
        if d: return d, len(sup)
    return 0, len(sup)


if __name__ == "__main__":
    log, a, b = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); n = a + b - 2; x, y = n, n + 1
    rng = random.Random(9)
    for line in open(log):
        if not line.startswith("ZERO"): continue
        s = "[" + line.split(" ", 3)[3].strip().replace("] [(", "], [(").replace(")] [", ")], [") + "]"
        Ts, c0, c1 = ast.literal_eval(s)
        items = [(bm(A + [x]), bm(B + [y])) for A, B in c0] + [(bm(A + [y]), bm(B + [x])) for A, B in c1]
        I = Info(items); K = (1 << n) - 1
        d0, _ = N1det(I, K, rng, tries=3); d1, ns = n1plus_det(I, K, rng)
        print("valid", valid_literal(items), "N1(K=U):", bool(d0), " N1+ (support", ns, "pairs):", bool(d1))
