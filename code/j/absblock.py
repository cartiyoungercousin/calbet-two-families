"""J: the abstract e = 2 split block (CALBET_J sec. 3).  K = [n], T-graph on K, two classes of items
(a'_i, b'_i) with a'_i & b'_i = T_i, |a'| = a-1, |b'| = b-1, R_i = K - a'_i - b'_i.
  d_i      = g_{T_i} (p_x ^ p_y)(R_i)
  X_ij     = < iota_{q_x} e_{a'_i}, e_{b'_j} ^ p_x >   (i in class xy, j in class yx), q_x = G p_x
  Y_ji     = < iota_{q_y} e_{a'_j}, e_{b'_i} ^ p_y >
Is det [[D1, X], [Y, D2]] != 0?  Option: impose within-class validity (each class is a valid family
w.r.t. the down-set of the T-graph on K).  Usage: py absblock.py a b SECONDS SEED valid(0/1) [pm]   (pm: T-graph a perfect matching of K)"""
import sys, time, random
import numpy as np
from jlib import *


def pairing(Aset, Bset, vec, n):
    """< iota_q e_A, e_B ^ p >  computed directly: sum_{u in A} q(u) * [e_{A-u} ^ e_B ^ p]."""
    return None


def entry_X(aI, bJ, q, p, K):
    s = 0
    for u in el(aI):
        rest = aI & ~(1 << u)
        if rest & bJ: continue
        left = K & ~(rest | bJ)
        if pc(left) != 1: continue
        r = el(left)[0]
        s ^= smul(q[u], p[r])
    return s


def block_det(items_xy, items_yx, Ts, n, rng):
    K = (1 << n) - 1
    g = {P: rnd(rng) for P in Ts}
    G = np.zeros((n, n), dtype=np.int64)
    for P in Ts:
        u, w = el(P); G[u, w] = G[w, u] = g[P]
    px = np.array([rnd(rng) for _ in range(n)]); py = np.array([rnd(rng) for _ in range(n)])
    qx = matmul(G, px[:, None])[:, 0]; qy = matmul(G, py[:, None])[:, 0]
    L = items_xy + items_yx; k1 = len(items_xy); m = len(L)
    M = np.zeros((m, m), dtype=np.int64)
    for t, (a1, b1) in enumerate(L):
        T = a1 & b1; r, s = el(K & ~(a1 | b1))
        M[t, t] = smul(g[T], smul(int(px[r]), int(py[s])) ^ smul(int(px[s]), int(py[r])))
    for t in range(k1):
        for u in range(k1, m):
            M[t, u] = entry_X(L[t][0], L[u][1], [int(v) for v in qx], [int(v) for v in px], K)
            M[u, t] = entry_X(L[u][0], L[t][1], [int(v) for v in qy], [int(v) for v in py], K)
    return det(M), M


def ok_pair(W, Ts, Uk):
    if W == 0: return False
    if pc(W) == 1 and (W & Uk): return False
    return W not in Ts


if __name__ == "__main__":
    a, b = int(sys.argv[1]), int(sys.argv[2]); secs = float(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
    need_valid = sys.argv[5] == "1"
    n = a + b - 2; t0 = time.time(); tot = zero = 0; maxm = 0
    while time.time() - t0 < secs:
        pts = list(range(n)); rng.shuffle(pts)
        pm_only = len(sys.argv) > 6 and sys.argv[6] == "pm"
        Ts = set(bm(pts[2 * t:2 * t + 2]) for t in range(n // 2 if pm_only else rng.randint(1, n // 2)))
        for _ in range(0 if pm_only else rng.choice([0, 1, 2, 3])):
            Ts.add(bm(rng.sample(range(n), 2)))
        Ts = sorted(Ts); Uk = 0
        for P in Ts: Uk |= P
        cls = [[], []]
        for _ in range(rng.choice([20, 60, 150])):
            c = rng.randint(0, 1); T = rng.choice(Ts)
            rest = [p for p in range(n) if not (T >> p) & 1]; rng.shuffle(rest)
            a1 = T | bm(rest[:a - 3]); b1 = T | bm(rest[a - 3:a - 3 + b - 3])
            if need_valid:
                good = all(ok_pair(a1 & bb, Ts, Uk) and ok_pair(aa & b1, Ts, Uk) for aa, bb in cls[c])
                if not good: continue
            elif (a1, b1) in cls[c]:
                continue
            cls[c].append((a1, b1))
        if not cls[0] or not cls[1]: continue
        d, M = block_det(cls[0], cls[1], Ts, n, rng)
        if d == 0:
            d, M = block_det(cls[0], cls[1], Ts, n, rng)
        tot += 1; maxm = max(maxm, len(cls[0]) + len(cls[1]))
        if d == 0:
            zero += 1
            if zero <= 3:
                print("ZERO", len(cls[0]), len(cls[1]), [el(P) for P in Ts],
                      [(el(x), el(y)) for x, y in cls[0]], [(el(x), el(y)) for x, y in cls[1]], flush=True)
    print("valid-within" if need_valid else "no-validity", "blocks", tot, "det zero", zero, "max size", maxm, flush=True)
