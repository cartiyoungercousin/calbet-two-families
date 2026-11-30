"""Self-test of r4lib and basic facts about the 248 excess-core entries."""
import random, json, sys
from collections import Counter
from r4lib import *

rng = random.Random(4)
# field axioms (sampled)
for _ in range(20000):
    a, b, c = rng.randrange(65536), rng.randrange(65536), rng.randrange(65536)
    assert mul(a, b) == mul(b, a)
    assert mul(a, b ^ c) == mul(a, b) ^ mul(a, c)
    assert mul(mul(a, b), c) == mul(a, mul(b, c))
    if a:
        assert mul(a, inv(a)) == 1
# det multiplicativity and rank/nullspace consistency
for n in range(1, 9):
    for _ in range(20):
        A = [[rnd(rng) for _ in range(n)] for _ in range(n)]
        B = [[rnd(rng) for _ in range(n)] for _ in range(n)]
        AB = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                s = 0
                for k in range(n):
                    s ^= mul(A[i][k], B[k][j])
                AB[i][j] = s
        assert det(AB) == mul(det(A), det(B))
        # singular matrix
        A2 = [r[:] for r in A]
        if n > 1:
            A2[0] = [A2[1][k] ^ mul(7, A2[n - 1][k]) if n > 2 else A2[1][k] for k in range(n)]
            assert det(A2) == 0 and rank(A2) < n
for _ in range(50):
    r, c = rng.randrange(1, 7), rng.randrange(1, 9)
    M = [[rnd(rng) if rng.random() < .7 else 0 for _ in range(c)] for _ in range(r)]
    ns = nullspace(M, c)
    assert len(ns) == c - rank(M)
    for x in ns:
        for row in M:
            s = 0
            for k in range(c):
                s ^= mul(row[k], x[k])
            assert s == 0
print("field/det/rank/nullspace self-test OK")

cores = load_cores()
print("entries", len(cores))
can = {}
stats = Counter()
for tag, nm, fam in cores:
    assert valid(fam), tag
    can.setdefault(canon(fam), []).append(tag)
    e = fam.N - fam.n
    u = len(fam.U)
    reg = "alpha(|U|<=n)" if u <= fam.n else "|U|=n+%d" % (u - fam.n)
    stats[(fam.a, fam.b, "e=%d" % e, reg)] += 1
print("distinct", len(can))
dups = [v for v in can.values() if len(v) > 1]
print("duplicates", dups)
for k, v in sorted(stats.items()):
    print(k, v)
c2 = Counter()
for tag, nm, fam in cores:
    u = len(fam.U)
    c2["alpha" if u <= fam.n else "n+%d" % (u - fam.n)] += 1
print(dict(c2))
print("max m/f", max(fam.m / f_ab(fam.a, fam.b) for _, _, fam in cores))
