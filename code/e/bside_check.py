r"""Numerical check of the two expansions of the meet (agent E, used for the B-side variant):
 sum_{Q in A, |Q|=2} F(Q) det(A\Q, B) = sum_{R in B, |R|=2} F(R) det(A, B\R)  (char 2, |A|+|B| = n+2),
for random vectors, and for configurations with A, B sharing 1 or 2 vectors (as for arcs)."""
import random
from itertools import combinations
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee"))
import rgf
mul = rgf.mul


def side(F, A, B, n, which):
    s = 0
    if which == "A":
        for Q in combinations(range(len(A)), 2):
            f = Fv(F, A[Q[0]], A[Q[1]], n)
            if f:
                cols = [A[k] for k in range(len(A)) if k not in Q] + B
                s ^= mul(f, rgf.det([list(r) for r in zip(*cols)]))
    else:
        for R in combinations(range(len(B)), 2):
            f = Fv(F, B[R[0]], B[R[1]], n)
            if f:
                cols = A + [B[k] for k in range(len(B)) if k not in R]
                s ^= mul(f, rgf.det([list(r) for r in zip(*cols)]))
    return s


def Fv(F, u, v, n):
    s = 0
    for p in range(n):
        for q in range(p + 1, n):
            if F[p][q]:
                t = mul(u[p], v[q]) ^ mul(u[q], v[p])
                if t: s ^= mul(F[p][q], t)
    return s


rng = random.Random(1); ok = tot = 0
for trial in range(300):
    a = rng.randint(2, 5); b = rng.randint(2, 6); n = a + b - 2
    F = [[rgf.rnd(rng) for _ in range(n)] for _ in range(n)]
    A = [[rgf.rnd(rng) for _ in range(n)] for _ in range(a)]
    B = [[rgf.rnd(rng) for _ in range(n)] for _ in range(b)]
    share = rng.choice([0, 1, 2])
    for k in range(min(share, a, b)): B[k] = list(A[k])
    tot += 1; ok += side(F, A, B, n, "A") == side(F, A, B, n, "B")
print("meet expansions agree", ok, "/", tot)
