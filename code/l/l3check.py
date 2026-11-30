"""Theorem L3 (PM pair-out kill) soundness + coverage.  e = 2, T a perfect matching of X, P = {x,y}.
Hypothesis H_y(P): every J-item has R_i not inside Zbar_y (partners of the y-labels inside J).
Special point: g generic on T_K, p_x generic, p_y generic on K minus Zbar_y and 0 on Zbar_y.
Claim: J-block triangular (order alpha < Pi < beta) with nonzero diagonal."""
import sys, json, random, warnings
warnings.filterwarnings("ignore")
from collections import Counter
import numpy as np
from llib import *
from pmpair import analyse
rng = random.Random(41)
agg = Counter()
for p in sys.argv[1:]:
    for l in open(p):
        r = json.loads(l)
        items = [(bm(A), bm(B)) for A, B in r["items"]]
        fam = Fam(items)
        if fam.e != 2: continue
        res = analyse(items, fam.X)
        if res is None: continue
        partner = {}
        for P in fam.Tset:
            u, w = el(P); partner[u] = w; partner[w] = u
        anyok = False
        for (x, y), (nJ, zx, zy, badx, bady) in res.items():
            for z, bad in ((y, bady), (x, badx)):
                if bad: continue
                other = x if z == y else y
                K = fam.Xm & ~bm([x, y])
                O = [x, y]
                J = [i for i, (A, B) in enumerate(items) if (A & bm(O)) and (B & bm(O))]
                Z = set()
                for i in J:
                    for j in J:
                        if i != j:
                            W = items[i][0] & items[j][1]
                            if pc(W) == 2 and (W >> z) & 1 and not (W >> other) & 1:
                                Z.add(el(W & ~(1 << z))[0])
                Zbar = {partner[u] for u in Z}
                Kl = el(K)
                Pz = {other: [rnd(rng) for _ in Kl], z: [0 if u in Zbar else rnd(rng) for u in Kl]}
                phi, V, pos, _ = phi_K(fam, K, rng, P=Pz)
                F = rand_alt(fam.n, rng, TK_support(fam, K, pos))
                M = M_of(fam, phi, F, V)[np.ix_(J, J)]
                adj = [[t for t in range(len(J)) if t != s and M[s, t]] for s in range(len(J))]
                tri = all(len(c) == 1 for c in sccs(len(J), adj))
                dg = all(M[s, s] for s in range(len(J)))
                agg[("L3 hyp holds", "triangular" if tri else "NOT_TRI", "diag_ok" if dg else "DIAG0")] += 1
                anyok = True
        agg[("family", "L3 certifies" if anyok else "L3 fails")] += 1
for k in sorted(agg): print(k, agg[k])
