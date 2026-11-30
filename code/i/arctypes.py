"""Arc statistics: |e & T_i|, |e & T_j|, r_ij == r_i, r_ij == r_j."""
import sys, random
from icommon import *
from collections import Counter
fams = load_sat(); random.Random(0).shuffle(fams)
c = Counter(); tot = 0
for name, items, a, b in fams[:int(sys.argv[1])]:
    s = S(items)
    for (i, j), (e, rij) in s.arcs.items():
        c[(pc(e & s.T[i]), pc(e & s.T[j]), rij == s.r[i], rij == s.r[j])] += 1; tot += 1
for k, v in sorted(c.items(), key=lambda kv: -kv[1]):
    print(k, v, round(v / tot, 3))
