import sys, json
from collections import Counter
from gf2m0 import *
fn, lim = sys.argv[1], int(sys.argv[2])
c = Counter(); n = 0
for ln, line in enumerate(open(fn)):
    if ln >= lim: break
    d = json.loads(line); fam = Fam(d["family"]); pm = partner_map(fam)
    for x in fam.X:
        st = structure(fam, x); K = st[5]; n += 1
        c["Pi_size_%d" % len(st[4])] += 1
        tests = {"K": [K], "single": [[w] for w in K], "pairQ": [[w, pm[w]] for w in K if w < pm[w]],
                 "K-w": [[u for u in K if u != w] for w in K], "K-Q": [[u for u in K if u not in (w, pm[w])] for w in K if w < pm[w]]}
        for nm, Zs in tests.items():
            if any(det_Z(st, Z) for Z in Zs): c[nm] += 1
        if good_Z(fam, x) is not None: c["any"] += 1
print(n, sorted(c.items()))
