"""Fraction of good disjoint mu at N = 12 (sample of families)."""
import sys, random, time
from icommon import *
fams = [f for f in load_sat() if f[2] + f[3] - 1 == 12]
random.Random(1).shuffle(fams)
for name, items, a, b in fams[:int(sys.argv[1])]:
    s = S(items); t0 = time.time()
    mus = pms_avoiding(s.N, s.Ts)
    g = sum(good_mu(s, mu) for mu in mus)
    print(name, a, b, "m", s.m, "mus", len(mus), "good", g, round(g / len(mus), 4), round(time.time() - t0, 1), flush=True)
