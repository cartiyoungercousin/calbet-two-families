"""Classify 2-cycles i->j (label e), j->i (label e') with e, e' disjoint."""
import sys, random
from icommon import *
from collections import Counter
fams = load_sat(); random.Random(0).shuffle(fams)
c = Counter()
for name, items, a, b in fams[:int(sys.argv[1])]:
    s = S(items)
    for (i, j), (e, rij) in s.arcs.items():
        if i < j and (j, i) in s.arcs:
            f, rji = s.arcs[(j, i)]
            if e & f:
                c["overlap"] += 1; continue
            Q = s.T[i] | s.T[j]
            k = pc((e | f) & Q)
            typ = (k, "Ti=Tj" if s.T[i] == s.T[j] else "Ti!=Tj", "r same" if {s.r[i], s.r[j]} == {rij, rji} else "r diff")
            c[typ] += 1
for k, v in sorted(c.items(), key=str):
    print(k, v)
