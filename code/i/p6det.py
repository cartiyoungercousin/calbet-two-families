"""Det-level P6 (CALBET_I.md section 7.3): T-pairs P with o_P = empty (every item has T = P or P
split).  Count them in the saturated and non-saturated PM families; where they occur, check the
three factors numerically: the split families alpha', beta' (on K = X - P) have generic det of
their own n'+1 meet matrix != 0 (via M_of after relabelling), and the whole family's det on the
space h = h_K + eps*g (g = triangles x-w-x') is nonzero at a random point."""
import sys, os, random
import numpy as np
import networkx as nx
from icommon import *
from m0test import classes
from census_full import free_fams
from blocks import reduced
from collections import Counter
rng = random.Random(4)
c = Counter()


def hK_plus_g(s, x, xp):
    """random h = h_K + eps g: h_K generic cycle-space vector of the complete graph on K, g(x,w) =
    g(x',w) = a_w, g(P) = sum a."""
    N = s.N; K = [u for u in range(N) if u not in (x, xp)]
    Hg = nx.complete_graph(K)
    h = np.zeros((N, N), dtype=np.int64)
    for cyc in nx.cycle_basis(Hg):
        cc = gf.rnd(rng)
        for k in range(len(cyc)):
            u, w = cyc[k], cyc[(k + 1) % len(cyc)]
            h[u, w] ^= cc; h[w, u] ^= cc
    eps = gf.rnd(rng); sig = 0
    for w in K:
        aw = gf.mul(eps, gf.rnd(rng)); sig ^= aw
        for z in (x, xp):
            h[z, w] ^= aw; h[w, z] ^= aw
    h[x, xp] ^= sig; h[xp, x] ^= sig
    assert not any(int(np.bitwise_xor.reduce(h[u])) for u in range(N))
    return h


for which, fams in (("sat", load_sat()), ("free", free_fams())):
    for name, items, a, b in fams:
        s = S(items); pm = partner_map(s); found = False
        for x in range(s.N):
            xp = pm[x]
            if x > xp:
                continue
            cl = classes(s, items, x, xp)
            if "o" in cl:
                continue
            found = True; c[(which, "P with o empty")] += 1
            ok = True
            for w in ("a", "b"):
                red = reduced(items, cl, x, xp, w)
                if not red:
                    continue
                it, a2, b2 = norm(red)
                if not is_np1(it):
                    X2 = U2 = 0
                    for A, B in it:
                        X2 |= A | B; U2 |= A & B
                    c[(which, "split family not n'+1 with U=X'", bin(X2).count("1") - (a2 + b2 - 1), X2 == U2)] += 1
                    continue
                s2 = S(it); G, v, _, _ = generic_Gv(s2.N, rng)
                d = gf.det(M_of(s2, G, v)) != 0
                c[(which, "split family LemmaN generic", d)] += 1
            h = hK_plus_g(s, x, xp)
            Hm = np.zeros((s.m, s.m), dtype=np.int64)
            for i in range(s.m):
                u, w = elems(s.T[i]); Hm[i, i] = h[u, w]
            for (i, j), (W, r) in s.arcs.items():
                u, w = elems(W); Hm[i, j] = h[u, w]
            c[(which, "det H(h_K+eps g) != 0", gf.det(Hm) != 0)] += 1
        c[(which, "families with such P")] += found
        c[(which, "families")] += 1
for k, v in sorted(c.items(), key=str):
    print(k, v)
