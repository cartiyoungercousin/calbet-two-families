"""GF(2^16) self-test: field axioms on samples, det multiplicativity, rank/det/inverse/nullspace consistency."""
import random, numpy as np
from r3lib import *
rng = random.Random(1)
for _ in range(2000):
    a, b, c = rnd(rng), rnd(rng), rnd(rng)
    assert smul(a, smul(b, c)) == smul(smul(a, b), c)
    assert smul(a, b ^ c) == smul(a, b) ^ smul(a, c)
    assert smul(a, inv(a)) == 1
bad = 0
for _ in range(200):
    n = rng.randint(1, 12)
    A = np.array([[rnd(rng) for _ in range(n)] for _ in range(n)]); B = np.array([[rnd(rng) for _ in range(n)] for _ in range(n)])
    assert det(matmul(A, B)) == smul(det(A), det(B))
    if det(A):
        assert rank(A) == n
        Ai = matinv(A); assert np.array_equal(matmul(A, Ai), np.eye(n, dtype=np.int64))
    k = rng.randint(1, n)
    L = np.array([[rnd(rng) for _ in range(k)] for _ in range(n)]); R = np.array([[rnd(rng) for _ in range(n + 2)] for _ in range(k)])
    P = matmul(L, R)
    rk = rank(P); ns = nullspace(P)
    assert rk + ns.shape[0] == n + 2 and rk <= k
    for x in ns:
        assert not np.any(matmul(P, x[:, None]))
    # det with repeated column is 0 ; char 2 => det(A) = det of any column permutation
    if n >= 2:
        A2 = A.copy(); A2[:, 1] = A2[:, 0]; assert det(A2) == 0
        perm = list(range(n)); rng.shuffle(perm); assert det(A[:, perm]) == det(A)
print("selftest OK")
