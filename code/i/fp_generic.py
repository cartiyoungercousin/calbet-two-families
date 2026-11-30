"""Generic det M on F_P = cycle space of T + star(x) + star(x') (P = {x,x'}), for every T-pair P.
If nonzero for some P, Lemma N holds for the family.  Report per family: #P with det != 0."""
import sys, random, json, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "g"))
from icommon import *
import pmsc
fams = load_sat(); rng = random.Random(5)
sel = sys.argv[1:]
from collections import Counter
c = Counter()
for name, items, a, b in fams:
    if sel and name not in sel and sel != ["all"]:
        continue
    s = S(items); good = 0
    for P in sorted(s.Ts):
        z, zp = elems(P)
        ok = False
        for _ in range(2):
            G, v = pmsc.build_h(s, pmsc.star(z, zp, s.N) + pmsc.star(zp, z, s.N), rng)
            if gf.det(M_of(s, G, v)):
                ok = True; break
        good += ok
    print(name, a, b, s.m, "P ok", good, "of", len(s.Ts), flush=True)
