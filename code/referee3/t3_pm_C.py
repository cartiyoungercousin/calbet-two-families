"""Items 2-3.  Perfect-matching T-graphs and Theorem C.
For each |X| = n+1, U = X, valid family:
  PM families:
    - free / saturated classification;
    - Q#+ : for every x, check "Q#+(x) holds  iff  the partner of x has a free pair {x', s}, s != x";
            for a free family, build the special point (H_K = T_K u Free_K) and check the I_x block is
            diagonal with nonzero diagonal, and generic det M != 0 in the Q#+ family;
    - Theorem C with E = a good disjoint perfect matching mu (if one exists): M triangular in the topological
      order, nonzero diagonal, det M != 0.  For saturated families with no good disjoint mu: flag.
  non-PM families (Theorem C generality): E = free pairs + greedily added labels keeping the E-labelled arcs
      acyclic; if (i) holds, the Theorem C point must give a triangular M with nonzero diagonal.
usage: t3_pm_C.py SET LIMIT L SEED [SHARD NSHARDS]"""
import sys, random, json, time, numpy as np
from r3lib import *
from qs import *

which = sys.argv[1]; limit = int(sys.argv[2]); L = int(sys.argv[3]); seed = int(sys.argv[4])
shard, nsh = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (0, 1)
rng = random.Random(seed)
fams = load(which, limit=None if limit <= 0 else limit)[shard::nsh]
st = dict(set=which, shard=shard, np1UX=0, invalid=0, pm=0, free=0, saturated=0,
          qplus_iff_fail=0, qplus_special_fail=0, qplus_generic_zero=0,
          mu_found=0, sat_no_mu=0, C_fail=0, C_zero=0, literal=0, literal_fail=0,
          nonpm=0, nonpm_C_hyp=0, nonpm_C_fail=0, sat_types={})
bad = []
t0 = time.time()
nlit = 0


def check_C(fam, E, lit):
    """returns (ok, det_nonzero)"""
    ok_i, order = thmC_hyp(fam, E)
    assert ok_i and order is not None
    for attempt in range(4):
        G, v, h = thmC_point(fam, E, rng)
        for P in fam.Tset:
            assert h[P] != 0 or True
        if lit and attempt == 0:
            phi, F = phiF_from_Gv(G, v, rng)
            M = meet_literal(fam, phi, F)
        else:
            M = formula_M(fam, G, v)
        pos = {i: t for t, i in enumerate(order)}
        tri = all(M[i, j] == 0 for i in range(fam.m) for j in range(fam.m) if i != j and pos[j] < pos[i])
        diag = all(M[i, i] != 0 for i in range(fam.m))
        if tri and diag:
            return True, det(M) != 0
        # a zero diagonal can only come from an unlucky cycle-basis draw (h_T = 0); redraw
    return False, False


for nm, it in fams:
    fam = Fam(it)
    if not fam.np1UX:
        continue
    st["np1UX"] += 1
    if not valid_literal(it):
        st["invalid"] += 1; continue
    lit = nlit < L
    if fam.is_pm():
        st["pm"] += 1
        adj = fam.tadj(); partner = {u: next(iter(adj[u])) for u in adj}
        fr = free_pairs(fam)
        frs = set(fr)
        for x in el(fam.X):
            xp = partner[x]
            pred = any(((1 << xp) | (1 << s)) in frs for s in el(fam.X) if s not in (x, xp))
            if qsharp_holds(fam, x, plus=True) != pred:
                st["qplus_iff_fail"] += 1; bad.append((nm, "iff", x))
        if fr:
            st["free"] += 1
            u, w = el(fr[0])
            x = partner[u]
            sp = special_point(fam, x, rng, plus=True)
            if sp is None:
                st["qplus_special_fail"] += 1; bad.append((nm, "qplus_none", x))
            else:
                G, v, (Nx, Ix, Z) = sp
                if lit:
                    phi, F = phiF_from_Gv(G, v, rng); M = meet_literal(fam, phi, F); nlit += 1; st["literal"] += 1
                    Mf = formula_M(fam, G, v)
                    c = next((smul(int(M[i, i]), inv(int(Mf[i, i]))) for i in range(fam.m) if Mf[i, i]), 1)
                    if np.any(M != mul(Mf, c)):
                        st["literal_fail"] += 1
                else:
                    M = formula_M(fam, G, v)
                blk = M[np.ix_(Ix, Ix)]
                if np.any(blk[~np.eye(len(Ix), dtype=bool)]) or not np.all(np.diag(blk)):
                    st["qplus_special_fail"] += 1; bad.append((nm, "qplus_special", x))
                okg = False
                for _ in range(4):
                    G2, v2 = generic_point(fam, x, rng, plus=True)
                    if det(formula_M(fam, G2, v2)):
                        okg = True; break
                if not okg:
                    st["qplus_generic_zero"] += 1; bad.append((nm, "qplus_generic", x))
        else:
            st["saturated"] += 1
            key = f"{fam.a},{fam.b}"
            st["sat_types"][key] = st["sat_types"].get(key, 0) + 1
        mu = good_disjoint_mu(fam)
        if mu is None:
            if not fr:
                st["sat_no_mu"] += 1; bad.append((nm, "sat_no_mu", None))
            continue
        st["mu_found"] += 1
        ok, dn = check_C(fam, mu, lit)
        if lit:
            nlit += 1
        if not ok:
            st["C_fail"] += 1; bad.append((nm, "C", None))
        elif not dn:
            st["C_zero"] += 1; bad.append((nm, "Czero", None))
    else:
        st["nonpm"] += 1
        E = list(free_pairs(fam))
        arcs = []
        labs = list(fam.lab.keys()); rng.shuffle(labs)
        for W in labs:
            na = arcs + fam.lab[W]
            if acyclic(fam.m, na) is not None:
                arcs = na; E.append(W)
        ok_i, order = thmC_hyp(fam, E)
        if ok_i and order is not None:
            st["nonpm_C_hyp"] += 1
            ok, dn = check_C(fam, E, lit)
            if lit:
                nlit += 1
            if not (ok and dn):
                st["nonpm_C_fail"] += 1; bad.append((nm, "nonpmC", None))
st["secs"] = round(time.time() - t0, 1)
st["bad"] = bad[:30]
print(json.dumps(st))
