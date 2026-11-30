"""Save the hand-provable N1 counterexamples (zero-block families) to data/ and re-check them with
the referee code: literal validity, zero block for every x, rank N_K < m for every K = X - x,
N_K nonsingular for some K = X - P + dummy, generic meet matrix M of full rank (Lemma N)."""
import json, random
from itertools import combinations
from common import *
import rmat
picks = [("pm_4_5.jsonl", 4466), ("pm_5_6.jsonl", 526), ("pm_5_8.jsonl", 237), ("pm_6_7.jsonl", 114)]
out = []
for fn, t in picks:
    r = json.loads(open("logs/" + fn).readlines()[t])
    a, b = r["a"], r["b"]; n = a + b - 2
    items = [(bits(A), bits(B)) for A, B in r["family"]]
    F = Fam(items); X = F.X(); Ts = F.Tset(); m = F.m
    assert rfam.valid(F) and rfam.shape_ok(F, a, b) and pc(X) == n + 1 and pc(F.U()) == n + 1
    partner = {}
    for P in Ts:
        u, v = elems(P); partner[u] = v; partner[v] = u
    zb = []; rk = []
    for x in elems(X):
        v = partner[x]
        R = [i for i, (A, B) in enumerate(items) if A >> v & 1]
        C = [j for j, (A, B) in enumerate(items) if B >> v & 1]
        nk = NK(items, X & ~(1 << x), random.Random(x))
        M = nk.matrix()
        assert all(M[i][j] == 0 for i in R for j in C)
        zb.append(len(R) + len(C) - m); rk.append(rgf.rank(M))
    dummy_ok = None
    for P in sorted(Ts):
        K = (X & ~P) | (1 << (n + 1))
        if detNK(items, K, 3):
            dummy_ok = elems(P); break
    rng = random.Random(9)
    rg = rgf.rank(rmat.Ctx(F, a, b, rmat.random_phi(rng, n + 2, n)).M(rmat.random_F(rng, n)))
    rec = dict(a=a, b=b, m=m, f=rfam.f_bound(a, b), zero_block_excess_per_x=zb, rank_N_K_per_x=rk,
               dummy_K_drops_pair=dummy_ok, rank_generic_M=rg, family=r["family"])
    out.append(rec)
    print({k: v for k, v in rec.items() if k != "family"})
json.dump(dict(note="Counterexamples to Lemma N1 with K inside the support (|X| = n+1, calT a perfect matching); "
               "det N_K == 0 for every K by a zero block (Frobenius-Koenig).", families=out),
          open("data/n1_counterexamples.json", "w"))
