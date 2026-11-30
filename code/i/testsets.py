"""Free choice of test sets (CALBET_I.md section 2).  Row i <-> e_{A_i}; a test set is any
(a-1)-set L; entry(i, L) = sum_{x in L, L-x subset A_i} v_x G(A_i minus (L-x)).
(1) sanity: L_j = X - B_j reproduces M_of.  (2) x-pivot family (v = e_x + p, G_K Tutte on T_K,
G(x,.) = G_K p) with modified tests for the class I_P (T_j = {x,x'}): L_j = A_j - {x,w_j} + y_j."""
import sys, random
import numpy as np
from icommon import *
from collections import Counter


def ent(A, L, G, v):
    tot = 0
    for x in elems(L):
        K = L & ~(1 << x)
        if K & ~A:
            continue
        Q = A & ~K
        u, w = elems(Q)
        tot ^= gf.mul(int(v[x]), int(G[u, w]))
    return tot


def matrix(items, tests, G, v):
    m = len(items)
    M = np.zeros((m, m), dtype=np.int64)
    for i, (A, B) in enumerate(items):
        for j, L in enumerate(tests):
            M[i, j] = ent(A, L, G, v)
    return M


def pivot_Gv(s, x, rng):
    N = s.N
    p = np.array([gf.rnd(rng) for _ in range(N)], dtype=np.int64); p[x] = 1
    G = np.zeros((N, N), dtype=np.int64)
    for T in s.Ts:
        u, w = elems(T)
        if x in (u, w):
            continue
        c = gf.rnd(rng); G[u, w] = G[w, u] = c
    q = gf.matmul(G, p.reshape(N, 1)).reshape(N)
    for u in range(N):
        if u != x:
            G[x, u] = G[u, x] = q[u]
    assert not gf.matmul(G, p.reshape(N, 1)).any()
    return G, p


if __name__ == "__main__":
    fams = load_sat(); rng = random.Random(0); rng.shuffle(fams)
    c = Counter()
    for name, items, a, b in fams[:int(sys.argv[1])]:
        s = S(items); X = s.X
        G, v, _, _ = generic_Gv(s.N, rng)
        M1 = M_of(s, G, v); M2 = matrix(items, [X & ~B for A, B in items], G, v)
        c["sanity_ok"] += bool((M1 == M2).all())
        found = False
        for x in range(s.N):
            for tr in range(4):
                G, v = pivot_Gv(s, x, rng)
                tests = []
                for (A, B), T in zip(items, s.T):
                    if (T >> x) & 1:
                        Sx = elems(A & ~T); Cy = elems(X & ~A)
                        w = rng.choice(Sx); y = rng.choice(Cy)
                        tests.append((A & ~((1 << x) | (1 << w))) | (1 << y))
                    else:
                        tests.append(X & ~B)
                if gf.det(matrix(items, tests, G, v)):
                    found = True; break
            if found:
                break
        c["pivot_modtest_found"] += found; c["fams"] += 1
    print(dict(c))
