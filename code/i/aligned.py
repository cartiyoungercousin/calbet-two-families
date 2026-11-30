"""Count b-arcs (Pi->alpha, beta->Pi labelled {x',w}) that are aligned (w in T_k, k the alpha/beta end)."""
import sys, random
from icommon import *
from m0test import classes
from collections import Counter
fams = load_sat(); random.Random(0).shuffle(fams)
c = Counter()
for name, items, a, b in fams[:int(sys.argv[1])]:
    s = S(items); pm = partner_map(s)
    for x in range(s.N):
        xp = pm[x]; cl = classes(s, items, x, xp)
        for (i, j), (W, r) in s.arcs.items():
            if (W >> xp) & 1 and (cl[i], cl[j]) in (("P", "a"), ("b", "P")):
                k = j if cl[i] == "P" else i
                w = elems(W & ~(1 << xp))[0]
                c[(cl[i] + cl[j], "aligned" if (s.T[k] >> w) & 1 else "non")] += 1
print(c)
