"""Leading-order matrix M_0 of the degeneration a = eps*a', b_w = beta_Q + eps*c_w on F_P
(CALBET_I.md section 5).  Hard classes: Pi (T=P), alpha (x in S, x' in C), beta (x in C, x' in S).
M_0: diag Pi: sigma = sum_w a'_w; diag alpha/beta: beta_{T_i}; arcs labelled {x,u}: a'_u on
alpha->beta, alpha->Pi, Pi->beta; arcs labelled {x',u}: beta_{Q(u)} on Pi->alpha, beta->Pi; all
other entries 0.  Test det M_0 != 0 for random parameters, for each P and orientation (x,x')."""
import sys, random
import numpy as np
from icommon import *
from collections import Counter


def classes(s, items, x, xp):
    cl = []
    for i, (A, B) in enumerate(items):
        T = s.T[i]
        if (T >> x) & 1:
            cl.append("P")
        elif (A >> x) & 1 and (B >> xp) & 1:
            cl.append("a")
        elif (B >> x) & 1 and (A >> xp) & 1:
            cl.append("b")
        else:
            cl.append("o")
    return cl


def M0(s, items, x, xp, rng):
    pm = partner_map(s)
    cl = classes(s, items, x, xp)
    H = [i for i in range(s.m) if cl[i] != "o"]
    idx = {i: k for k, i in enumerate(H)}
    ap = {w: gf.rnd(rng) for w in range(s.N) if w not in (x, xp)}
    bet = {}
    for T in s.Ts:
        if T != (1 << x) | (1 << xp):
            bet[T] = gf.rnd(rng)
    sig = 0
    for w in ap:
        sig ^= ap[w]
    M = np.zeros((len(H), len(H)), dtype=np.int64)
    for i in H:
        M[idx[i], idx[i]] = sig if cl[i] == "P" else bet[s.T[i]]
    for (i, j), (W, r) in s.arcs.items():
        if i not in idx or j not in idx:
            continue
        ci, cj = cl[i], cl[j]
        if (W >> x) & 1 and (ci, cj) in (("a", "b"), ("a", "P"), ("P", "b")):
            u = elems(W & ~(1 << x))[0]; M[idx[i], idx[j]] = ap[u]
        elif (W >> xp) & 1 and (ci, cj) in (("P", "a"), ("b", "P")):
            u = elems(W & ~(1 << xp))[0]; M[idx[i], idx[j]] = bet[(1 << u) | (1 << pm[u])]
    return M, Counter(cl)


if __name__ == "__main__":
    fams = load_sat(); rng = random.Random(0); rng.shuffle(fams)
    c = Counter()
    for name, items, a, b in fams[:int(sys.argv[1])]:
        s = S(items); pm = partner_map(s); nok = 0
        for x in range(s.N):
            M, cc = M0(s, items, x, pm[x], rng)
            ok = gf.det(M) != 0 or gf.det(M0(s, items, x, pm[x], rng)[0]) != 0
            nok += ok
        c["fams"] += 1; c["all_x_ok"] += nok == s.N; c["some_x_ok"] += nok > 0
    print(dict(c))
