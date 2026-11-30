"""Lemma V check: det M(G,v) = prod_i v(r_i)/v(T_i) * det H(h), h_e = G_e v_u v_w (in Z, the cycle
space of K_X), H_ii = h(T_i), H_ij = h(W_ij) on arcs.  Random (G, v) with Gv = 0, all 8018 + odd np1."""
import sys, random
import numpy as np
from icommon import *
rng = random.Random(2)
fams = load_sat()[:int(sys.argv[1])] + [(n, it, a, b) for n, it, a, b in load_set("np1", limit=40)]
ok = tot = 0
for name, items, a, b in fams:
    s = S(items)
    G, v, _, _ = generic_Gv(s.N, rng)
    if not all(int(x) for x in v):
        continue
    H = np.zeros((s.m, s.m), dtype=np.int64)
    hv = lambda e: gf.mul(int(G[elems(e)[0], elems(e)[1]]), gf.mul(int(v[elems(e)[0]]), int(v[elems(e)[1]])))
    for i in range(s.m):
        H[i, i] = hv(s.T[i])
    for (i, j), (W, r) in s.arcs.items():
        H[i, j] = hv(W)
    # h in the cycle space
    for u in range(s.N):
        t = 0
        for w in range(s.N):
            if w != u:
                t ^= hv((1 << u) | (1 << w))
        assert t == 0
    c = 1
    for i in range(s.m):
        p, q = elems(s.T[i])
        c = gf.mul(c, gf.mul(int(v[s.r[i]]), gf.inv(gf.mul(int(v[p]), int(v[q])))))
    tot += 1; ok += gf.det(M_of(s, G, v)) == gf.mul(c, gf.det(H))
print("Lemma V:", ok, "/", tot)
