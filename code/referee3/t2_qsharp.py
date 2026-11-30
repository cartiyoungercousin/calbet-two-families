"""Item 1, Theorem Q#.  For each |X| = n+1, U = X family whose T-graph is not a perfect matching:
  - every non-cut vertex x of a T-component with >= 3 vertices satisfies Q#(x)        [combinatorial claim]
  - at the proof's special point (G_K, p): G v = 0, the I_x block of M is diagonal with nonzero diagonal,
    every arc with x not in W has entry 0                                              [steps 3-5]
  - at a generic point of the x-pivot family: det M != 0 and det M = prod_{i not in I_x} M_ii * det M[I_x]
  - for the first L families the meet matrix is the literal (G3) one, via (phi, F) built from (G, v).
usage: t2_qsharp.py SET LIMIT L SEED [SHARD NSHARDS]"""
import sys, random, json, time, numpy as np
from r3lib import *
from qs import *

which = sys.argv[1]; limit = int(sys.argv[2]); L = int(sys.argv[3]); seed = int(sys.argv[4])
shard, nsh = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (0, 1)
rng = random.Random(seed)
fams = load(which, limit=None if limit <= 0 else limit)
fams = fams[shard::nsh]
st = dict(set=which, shard=shard, seen=0, np1UX=0, invalid=0, pm=0, tested=0, odd=0, even=0,
          noncut_fail=0, special_fail=0, offx_nonzero=0, generic_zero_after_redraw=0, factor_fail=0,
          literal=0, literal_mism=0, control_generic_offdiag=0, redraws=0, cut_vertices_with_Qsharp=0)
bad = []
t0 = time.time()
for nm, it in fams:
    st["seen"] += 1
    fam = Fam(it)
    if not fam.np1UX:
        continue
    st["np1UX"] += 1
    if not valid_literal(it):
        st["invalid"] += 1; continue
    if fam.is_pm():
        st["pm"] += 1; continue
    st["tested"] += 1
    st["odd" if fam.N % 2 else "even"] += 1
    nc = noncut_big(fam)
    assert nc
    for x in nc:
        if not qsharp_holds(fam, x):
            st["noncut_fail"] += 1; bad.append((nm, "noncut", x))
    for x in el(fam.X):
        if x not in nc and qsharp_holds(fam, x):
            st["cut_vertices_with_Qsharp"] += 1
    x = rng.choice(nc)
    sp = special_point(fam, x, rng)
    G, v, (Nx, Ix, Z) = sp
    lit = st["tested"] <= L
    if lit:
        phi, F = phiF_from_Gv(G, v, rng)
        M = meet_literal(fam, phi, F)
        Mf = formula_M(fam, G, v)
        # constant c from any nonzero formula diagonal entry
        c = next((smul(int(M[i, i]), inv(int(Mf[i, i]))) for i in range(fam.m) if Mf[i, i]), 1)
        st["literal"] += 1
        if np.any(M != mul(Mf, c)):
            st["literal_mism"] += 1; bad.append((nm, "literal", x))
    else:
        M = formula_M(fam, G, v)
    Ixs = set(Ix)
    blk = M[np.ix_(Ix, Ix)]
    if np.any(blk[~np.eye(len(Ix), dtype=bool)]) or not np.all(np.diag(blk)):
        st["special_fail"] += 1; bad.append((nm, "special", x))
    for (i, j), (W, r) in fam.arcs.items():
        if not (W >> x) & 1 and M[i, j]:
            st["offx_nonzero"] += 1
    # generic point of the x-pivot family
    ok = False
    for attempt in range(5):
        G2, v2 = generic_point(fam, x, rng)
        if lit and attempt == 0:
            phi, F = phiF_from_Gv(G2, v2, rng)
            M2 = meet_literal(fam, phi, F)
        else:
            M2 = formula_M(fam, G2, v2)
        d = det(M2)
        if attempt == 0 and len(Ix) > 1:
            b2 = M2[np.ix_(Ix, Ix)]
            if np.any(b2[~np.eye(len(Ix), dtype=bool)]):
                st["control_generic_offdiag"] += 1
        out = [i for i in range(fam.m) if i not in Ixs]
        prod = 1
        for i in out:
            prod = smul(prod, int(M2[i, i]))
        if d != smul(prod, det(M2[np.ix_(Ix, Ix)])):
            st["factor_fail"] += 1; bad.append((nm, "factor", x))
        if d:
            ok = True; break
        st["redraws"] += 1
    if not ok:
        st["generic_zero_after_redraw"] += 1; bad.append((nm, "generic0", x))
st["secs"] = round(time.time() - t0, 1)
st["bad"] = bad[:20]
print(json.dumps(st))
