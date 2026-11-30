"""Consistency checks for Proposition Q on the samples: (1) the I_x-block entries of N_K equal
q_w * p_r (q = Lambda_K(p, .), r = X minus (A_i u B_j)) exactly, at random points; (2) whenever Q(x)
holds, det N_K != 0 numerically; (3) det N_K = prod_{i not in I_x} N_ii * det N[I_x]."""
import json, glob, random
from common import *
from propQ import analyse
bad = [0, 0, 0]; tot = [0, 0, 0]
for f in sorted(glob.glob("logs/sample/np1_*.jsonl")):
    for l in list(open(f))[:60]:
        r = json.loads(l); a, b = r["a"], r["b"]
        items = [(bits(A), bits(B)) for A, B in r["family"]]
        F = Fam(items); X = F.X()
        Ts = F.Tset()
        for x in elems(X):
            K = X & ~(1 << x)
            nk = NK(items, K, random.Random(x))
            p = nk.psi[x]
            I = [i for i, (A, B) in enumerate(items) if (A & B) >> x & 1]
            def q(w):
                return nk.Lam(x, w)
            for i in I:
                for j in I:
                    tot[0] += 1
                    W = items[i][0] & items[j][1]
                    if pc(W) != 2: pred = 0
                    else:
                        w = elems(W & ~(1 << x))[0]; rr = elems(X & ~(items[i][0] | items[j][1]))[0]
                        pred = rgf.mul(q(w), p[rr])
                    bad[0] += pred != nk.entry(i, j)
            M = nk.matrix()
            dfull = rgf.det(M)
            prod = 1
            for i in range(len(items)):
                if i not in I: prod = rgf.mul(prod, M[i][i])
            prod = rgf.mul(prod, rgf.det([[M[i][j] for j in I] for i in I]))
            tot[2] += 1; bad[2] += prod != dfull
        # (2): Q certificate -> some x with det != 0 (analyse returns whether some x satisfies Q)
        if analyse(items, X)[0]:
            tot[1] += 1
            bad[1] += not any(detNK(items, X & ~(1 << x), x) for x in elems(X))
print("entry formula: mismatches", bad[0], "of", tot[0])
print("Q-certified families with no nonzero det N_K:", bad[1], "of", tot[1])
print("block factorisation mismatches:", bad[2], "of", tot[2])
