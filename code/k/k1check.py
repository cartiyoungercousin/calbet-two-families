"""Lemma K1 check: h = sum over Q != P of beta_Q * triangle(x'; Q) lies in the cycle space, and for
F' = {i : T_i != P}, H_{F'}(h) has nonzero det (it is triangular).  Uses referee-4 H_matrix."""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd, sccs
from itools import H_matrix, vertex_sums_zero, partner, pair
rng = random.Random(4); tot = ok = 0
for fn in sys.argv[1:]:
    for line in open(fn):
        fam = Fam(json.loads(line)["family"])
        for x in fam.X:
            xp = partner(fam, x); P = pair(x, xp)
            sub = Fam([fam.items[i] for i in range(fam.m) if fam.T[i] != P])
            h = {}
            for Q in fam.Tset:
                if Q == P: continue
                bq = rnd(rng); q, qb = sorted(Q)
                for e in (Q, pair(xp, q), pair(xp, qb)):
                    h[e] = h.get(e, 0) ^ bq
            assert vertex_sums_zero(fam.X, h)
            H = H_matrix(sub, h)
            arcs = {i: [j for j in range(sub.m) if j != i and H[i][j]] for i in range(sub.m)}
            acyc = all(len(c) == 1 for c in sccs(list(range(sub.m)), arcs))
            tot += 1; ok += (det(H) != 0 and acyc)
print("K1 checks", tot, "triangular & det != 0:", ok)
