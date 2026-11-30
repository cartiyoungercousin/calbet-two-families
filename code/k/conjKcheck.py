"""Independent check of a conjK 'only' solution: {p} ∪ sol is valid and det M_0(x) == 0 (generic, referee-4),
while the partner orientation is tested too."""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd, valid
import itools
itools.partner = lambda fam, u: u ^ 1   # PM {2k,2k+1}; configurations need not contain every T
from itools import M0, pair
rng = random.Random(2)
for rec in json.load(open(sys.argv[1])):
    fam = Fam([rec["p"]] + rec["sol"])
    if fam.N != len(set().union(*[set(A) | set(B) for A, B in fam.items])): pass
    out = []
    for x in (0, 1):
        K = [w for w in fam.X if w not in (0, 1)]
        nz = any(det(M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, w ^ 1): rnd(rng) for w in K})[0]) for _ in range(4))
        nz1 = any(det(M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, w ^ 1): 1 for w in K})[0]) for _ in range(4))
        out.append((nz, nz1))
    print("m", fam.m, "valid", valid(fam), "(generic, beta=1) det M0(x) != 0 for x=0,1:", out)
