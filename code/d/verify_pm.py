"""Independent re-check (referee code rmat.KCtx) of N1 counterexamples from gen_pm.py:
for one family per (a,b): validity (literal checker), rank of N_K for every K = X - x, the Hall
obstruction count |I_xv| - #{j : X minus Y_j = {v}} (v = partner of x), the rank with K = X - P + dummy,
and the generic meet-matrix rank (Lemma N)."""
import json, glob, random
from common import *
import rmat

for f in sorted(glob.glob("logs/pm_*.jsonl")):
    r = json.loads(open(f).readline())
    a, b = r["a"], r["b"]; n = a + b - 2
    items = [(bits(A), bits(B)) for A, B in r["family"]]
    F = Fam(items); X = F.X(); N = n + 2; m = F.m
    assert rfam.valid(F) and rfam.shape_ok(F, a, b)
    Ts = F.Tset(); partner = {}
    for P in Ts:
        u, v = elems(P); partner[u] = v; partner[v] = u
    rows = []
    for x in elems(X):
        K = X & ~(1 << x)
        rk = 0
        for s in range(3):
            kc = rmat.KCtx(F, a, b, K, random.Random(10 * x + s), N)
            lam = {c: rgf.rnd(random.Random(97 * s + x)) for c in range(len(kc.TK))}
            rk = max(rk, rgf.rank([[rmat.lin(kc.class_coeffs(i, j), lam) for j in range(m)] for i in range(m)]))
        v = partner[x]
        Ixv = sum(1 for A, B in items if (A & B) == (1 << x | 1 << v))
        rv = sum(1 for A, B in items if (X & ~(A | B)) == (1 << v))
        rows.append((x, rk, max(0, Ixv - rv)))
    P = sorted(Ts)[0]
    Kd = (X & ~P) | (1 << (n + 1))
    kc = rmat.KCtx(F, a, b, Kd, random.Random(5), N)
    lam = {c: rgf.rnd(random.Random(c + 1)) for c in range(len(kc.TK))}
    rd = rgf.rank([[rmat.lin(kc.class_coeffs(i, j), lam) for j in range(m)] for i in range(m)])
    rng = random.Random(1)
    rg = rgf.rank(rmat.Ctx(F, a, b, rmat.random_phi(rng, N, n)).M(rmat.random_F(rng, n)))
    print(json.dumps(dict(file=f.replace("\\", "/").split("/")[-1], a=a, b=b, m=m, f=rfam.f_bound(a, b),
                          rank_N_K_per_x=[t[1] for t in rows], hall_deficit_per_x=[t[2] for t in rows],
                          rank_dummy=rd, rank_generic_M=rg)))
