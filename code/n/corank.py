"""GF(2) corank of each E_x, compared with |Pi_P(x)| (items with T_i = the T-pair of x),
and the size of the 'x in T_i' row set.  Also checks whether kernel vectors are supported on Pi."""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "referee4"))
from r4lib import Fam
from hyperplane import pm_structure, arcs
def gf2_rank_and_kernel(rows, m):
    # rows: list of int bitmasks (row i, bit j); returns rank and a basis of right kernel
    piv = {}; R = [r for r in rows]
    basis_rows = []
    for r in R:
        for c, pr in piv.items():
            if (r >> c) & 1: r ^= pr
        if r:
            c = (r & -r).bit_length() - 1
            for cc in list(piv):
                if (piv[cc] >> c) & 1: piv[cc] ^= r
            piv[c] = r
    rank = len(piv)
    free = [j for j in range(m) if j not in piv]
    ker = []
    for f in free:
        v = 1 << f
        for c, pr in piv.items():
            if (pr >> f) & 1: v |= 1 << c
        ker.append(v)
    return rank, ker
fn = sys.argv[1]; lim = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
for ln, line in enumerate(open(fn)):
    if ln >= lim: break
    rec = json.loads(line); fam = Fam(rec["family"], rec.get("name", str(ln)))
    st = pm_structure(fam)
    if st is None: continue
    pairs, part = st; lab = arcs(fam); m = fam.m
    out = []
    for x in fam.X:
        rows = [0]*m
        for i in range(m):
            if x not in fam.T[i]: rows[i] |= 1 << i
        for i, j, W in lab:
            if x in W: rows[i] |= 1 << j
        rank, ker = gf2_rank_and_kernel(rows, m)
        Pi = sum(1 for t in fam.T if tuple(sorted(t)) == part[x])
        xin = [i for i in range(m) if x in fam.T[i]]
        onPi = all(all(((v >> i) & 1) == 0 or x in fam.T[i] for i in range(m)) for v in ker)
        out.append(f"x{x}:cork{m-rank}/Pi{Pi}{'*' if onPi else ''}")
    print(fam.name, (fam.a, fam.b), "m", m, " ".join(out), flush=True)
