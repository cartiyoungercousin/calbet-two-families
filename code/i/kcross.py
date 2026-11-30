"""Obstruction to a degeneration with h nonzero on pairs inside K = X - P: count arcs with label
inside K by class pair (Pi, alpha, beta, o).  Cross-class K-labelled arcs couple the would-be
blocks at the same order as the reduced families' own arcs."""
import sys, random
from icommon import *
from m0test import classes
from collections import Counter
fams = load_sat(); random.Random(1).shuffle(fams)
c = Counter(); fam_cyc = Counter()
import networkx as nx
for name, items, a, b in fams[:int(sys.argv[1])]:
    s = S(items); pm = partner_map(s)
    for x in range(s.N):
        xp = pm[x]
        if x > xp:
            continue
        cl = classes(s, items, x, xp); P = (1 << x) | (1 << xp)
        D = nx.DiGraph(); D.add_nodes_from(range(s.m))
        for (i, j), (W, r) in s.arcs.items():
            if not W & P:
                c[cl[i] + cl[j]] += 1; D.add_edge(i, j)
        # is some Pi item on a cycle of K-labelled arcs?
        onc = set()
        for comp in nx.strongly_connected_components(D):
            if len(comp) > 1:
                onc |= comp
        fam_cyc["P-pairs"] += 1
        fam_cyc["Pi item on a K-labelled cycle"] += any(cl[i] == "P" for i in onc)
        fam_cyc["alpha-beta K-coupled"] += any(cl[i] + cl[j] in ("ab", "ba") for (i, j), (W, r) in s.arcs.items() if not W & P)
print(sorted(c.items(), key=lambda kv: -kv[1])); print(dict(fam_cyc))
