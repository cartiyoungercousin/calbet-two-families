"""Smallest found counterexample to Lemma L7 as stated (no U = X hypothesis): det N^H_K differs from
prod_{i not in J} g_T pi(R_i) * det N^H_K[J].  Re-verified at independent points; the offending
nonzero entry (singleton label {w}, w not in U, term Q = {w,u} with Q in L) is printed."""
import json, random, time
from r5lib import *
rng = random.Random(77)
best = None
t0 = time.time()
while time.time() - t0 < 100:
    a, b = rng.choice([(3, 4), (4, 4), (3, 5), (4, 5)])
    n = a + b - 2; N = n + 2
    E = random_graph(N, rng, "partial")
    items = gen_family(a, b, N, E, rng, tries=600, mmax=rng.randrange(3, 12))
    fam = Fam(items)
    if len(items) < 3 or not valid(fam) or fam.N != N:
        continue
    for P in fam.Tset:
        K = sorted(set(fam.X) - P)
        O = set(P)
        J = [i for i in range(fam.m) if (fam.items[i][0] & O) and (fam.items[i][1] & O)]
        Js = set(J)
        inJ, touch = set(), set()
        for i in range(fam.m):
            for j in range(fam.m):
                if i != j:
                    W = fam.W(i, j)
                    if len(W) == 2 and W <= set(K):
                        (inJ if (i in Js and j in Js) else touch).add(W)
        L = inJ - touch
        H = [Q for Q in fam.Tset if Q <= set(K)] + sorted(L, key=sorted)
        bad = 0
        for _ in range(3):
            phi, F, g, p = NK_phiF(fam, K, rng, Fsupport=H)
            M = meet_literal(fam, phi, F)
            prod = 1
            for i in range(fam.m):
                if i not in Js:
                    prod = mul(prod, mul(g[fam.T[i]], plucker_R(fam, K, p, fam.R[i])))
            if det(M) != mul(prod, det([[M[i][j] for j in J] for i in J]) if J else 1):
                bad += 1
                off = [(i, j, sorted(fam.W(i, j))) for i in range(fam.m) for j in range(fam.m)
                       if i != j and (i not in Js or j not in Js) and M[i][j]]
        if bad and (best is None or fam.m < best["m"]):
            best = {"a": a, "b": b, "m": fam.m, "items": [[sorted(A), sorted(B)] for A, B in fam.items],
                    "P": sorted(P), "J": J, "L": [sorted(q) for q in L], "U": sorted(fam.U), "X": fam.X,
                    "fails_of_3_draws": bad, "nonzero_entries_touching_o": off}
print(json.dumps(best))
