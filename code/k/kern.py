"""Kernel structure of M_0(x) at the bad T-pair: nullity and supports of right/left kernel vectors."""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, rank, rnd, nullspace
import itools
itools.partner = lambda fam, u: u ^ 1
from itools import M0, pair
rng = random.Random(1)
for fn in sys.argv[1:]:
    rec = json.load(open(fn)); rec = rec[0] if isinstance(rec, list) else rec
    fam = Fam(rec["family"]); N = fam.N
    for x in (0, 1):
        K = [w for w in range(N) if w not in (x, x ^ 1)]
        M, hard, cl = M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, w ^ 1): rnd(rng) for w in K})
        n = len(M); r = rank(M)
        ns = nullspace(M, n); MT = [list(c) for c in zip(*M)]; ls = nullspace(MT, n)
        sup = lambda vs: [[cl[hard[k]] for k in range(n) if v[k]] for v in vs]
        print(fn.split('/')[-1], "x", x, "size", n, "nullity", n - r, "right-kernel supports", [len(s) for s in sup(ns)], "left", [len(s) for s in sup(ls)],
              "Pi in right", [s.count("Pi") for s in sup(ns)], "Pi in left", [s.count("Pi") for s in sup(ls)], "t_P", sum(1 for k in hard if cl[k] == "Pi"))
