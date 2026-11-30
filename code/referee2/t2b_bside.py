"""Item 2, B-side variant, direct test: F(phi R)=0 for all pairs W<=R<=B_j  =>  c_i ^ phi(B_j) = 0,
while the A-side condition fails (some Q with W<=Q<=A_i has F(phi Q) != 0)."""
import random, itertools, json
import numpy as np
import gf, rlib
rng = random.Random(3)
tests = bad = genuine = 0
for t in range(300):
    a = rng.randrange(3, 6); b = a + rng.randrange(0, 3); n = a + b - 2
    w = rng.choice([1, 2])
    pts = list(range(a + b - w))
    Wset = pts[:w]; Ai = Wset + pts[w:a]; Bj = Wset + pts[a:a + b - w]
    phi = {x: gf.rndvec(n, rng) for x in pts}
    pairsB = [R for R in itertools.combinations(sorted(Bj), 2) if set(Wset) <= set(R)]
    # alternating matrices basis
    basis = [(p, q) for p in range(n) for q in range(p + 1, n)]
    rows = []
    for R in pairsB:
        u, v = phi[R[0]], phi[R[1]]
        rows.append([gf.mul(int(u[p]), int(v[q])) ^ gf.mul(int(u[q]), int(v[p])) for (p, q) in basis])
    N = gf.nullspace(np.array(rows, dtype=np.int64))
    coef = gf.rndvec(N.shape[0], rng)
    vec = np.zeros(len(basis), dtype=np.int64)
    for k in range(N.shape[0]):
        vec ^= gf.vmul(N[k], int(coef[k]))
    Fm = np.zeros((n, n), dtype=np.int64)
    for k, (p, q) in enumerate(basis):
        Fm[p, q] = Fm[q, p] = vec[k]
    assert all(rlib.form(Fm, phi[R[0]], phi[R[1]]) == 0 for R in pairsB)
    c = rlib.cvecs([set(Ai)], phi, Fm, n)[0]
    beta = rlib.wedge_many([phi[x] for x in sorted(Bj)], n)
    val = rlib.pair(c, beta, n, a - 2)
    Aside_fail = any(rlib.form(Fm, phi[Q[0]], phi[Q[1]]) != 0 for Q in itertools.combinations(sorted(Ai), 2) if set(Wset) <= set(Q))
    tests += 1; genuine += Aside_fail; bad += (val != 0)
r = dict(bside_tests=tests, bside_bad=bad, aside_condition_failed=genuine)
print(json.dumps(r)); open("logs/t2b_bside.json", "w").write(json.dumps(r))
