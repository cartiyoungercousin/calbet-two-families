"""M_0 with a' = e_{w0} (single point) and generic beta: det != 0 for some (x, w0)?  Compare with
D0-acyclicity (crit0) and generic a'."""
import sys, random
import numpy as np
from icommon import *
from m0test import classes
from crit0 import crit0
from collections import Counter


def M0w(s, items, x, xp, w0, rng):
    pm = partner_map(s); cl = classes(s, items, x, xp)
    H = [i for i in range(s.m) if cl[i] != "o"]; idx = {i: k for k, i in enumerate(H)}
    bet = {T: gf.rnd(rng) for T in s.Ts}
    M = np.zeros((len(H), len(H)), dtype=np.int64)
    for i in H:
        M[idx[i], idx[i]] = 1 if cl[i] == "P" else bet[s.T[i]]
    for (i, j), (W, r) in s.arcs.items():
        if i not in idx or j not in idx:
            continue
        ci, cj = cl[i], cl[j]
        if W == (1 << x) | (1 << w0) and (ci, cj) in (("a", "b"), ("a", "P"), ("P", "b")):
            M[idx[i], idx[j]] = 1
        elif (W >> xp) & 1 and (ci, cj) in (("P", "a"), ("b", "P")):
            u = elems(W & ~(1 << xp))[0]; M[idx[i], idx[j]] = bet[(1 << u) | (1 << pm[u])]
    return M


if __name__ == "__main__":
  fams = load_sat(); rng = random.Random(0); rng.shuffle(fams)
  c = Counter()
  for name, items, a, b in fams[:int(sys.argv[1])]:
    s = S(items); pm = partner_map(s)
    single = any(gf.det(M0w(s, items, x, pm[x], w0, rng)) for x in range(s.N) for w0 in range(s.N) if w0 not in (x, pm[x]))
    acy = bool(crit0(s, items))
    c[("single", single, "acyc", acy)] += 1
  print(dict(c))
