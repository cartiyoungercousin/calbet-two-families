"""Subclass test: exist x, s such that no arc labelled {x',s} goes from an item with x in B to an
item with x in A ('dangerous').  Then E(x,s) is acyclic (CALBET_I.md section 4)."""
import sys, json, os
from swapstar import *
from collections import Counter, defaultdict
agg = defaultdict(Counter)
for name, items, a, b in load_sat():
    s = S(items); pm = partner_map(s); ok = 0; ok_and_acyc = 0
    for x in range(s.N):
        xp = pm[x]
        for sp in range(s.N):
            if sp in (x, xp):
                continue
            e = (1 << xp) | (1 << sp)
            dang = any((items[i][1] >> x) & 1 and (items[j][0] >> x) & 1 for i, j in s.lab.get(e, []))
            if not dang:
                ok += 1
                assert acyc(s, E_swap(s, x, sp, True))
    agg[(a, b)]["fams"] += 1; agg[(a, b)]["subclass"] += ok > 0
for k in sorted(agg):
    print(k, dict(agg[k]))
