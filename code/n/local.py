"""Local criterion at a point x for the lambda == 1 hyperplane pencil.

E_y (y in X): diag [y notin T_i], off-diag [y in A_i & B_j] on 2-arcs.  Fact (hand proof, note
CALBET_N.md): corank E_x = p = |Pi| where Pi = {i : x in T_i}; kernels
    R e_j = e_j + sum_{k in alpha, arc (k,j) labelled with x} e_k          (j in Pi)
    L e_i = e_i + sum_{k in beta,  arc (i,k) labelled with x} e_k          (i in Pi)
(alpha: x in A_k - T_k; beta: x in B_k - T_k).  Then
    det(E_x + t E') = t^p * kappa * det(L^T E' R) + O(t^{p+1}),  kappa != 0,
so if Q(l) = sum_{y != x} l_y L^T E_y R is generically nonsingular, det H(l) != 0 (Lemma N).

This script: verifies the corank claim (GF(2)) and the kernel formulas, then for each x tests
whether Q(l) is generically nonsingular (6 random points over GF(2^16)); p = 0 counts as success.
Reports per family the number of points x that pass, and cross-references D'-failing data.
Usage: py -3.14 local.py file.jsonl [limit]
"""
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "referee4"))
from r4lib import Fam, det, mul, rnd
from hyperplane import pm_structure, arcs


def Emat(fam, lab, y):
    m = fam.m
    E = {}
    for i in range(m):
        if y not in fam.T[i]:
            E[(i, i)] = 1
    for i, j, W in lab:
        if y in W:
            E[(i, j)] = 1
    return E


def gf2_rank(rows):
    piv = []
    for r in rows:
        for p in piv:
            r = min(r, r ^ p)
        if r:
            piv.append(r)
    return len(piv)


def analyse(fam, lab, rng, S=6):
    m = fam.m
    res = {}
    arcs_by = {}
    for i, j, W in lab:
        arcs_by.setdefault((i, j), W)
    for x in fam.X:
        Pi = [i for i in range(m) if x in fam.T[i]]
        alpha = [k for k in range(m) if x in fam.items[k][0] and x not in fam.T[k]]
        beta = [k for k in range(m) if x in fam.items[k][1] and x not in fam.T[k]]
        p = len(Pi)
        # corank check
        Ex = Emat(fam, lab, x)
        rows = [0] * m
        for (i, j) in Ex:
            rows[i] |= 1 << j
        assert m - gf2_rank(rows) == p, (fam.name, x)
        # kernel vectors
        Rv, Lv = [], []
        for j in Pi:
            v = {j}
            for k in alpha:
                W = arcs_by.get((k, j))
                if W is not None and x in W:
                    v ^= {k}
            Rv.append(v)
        for i in Pi:
            u = {i}
            for k in beta:
                W = arcs_by.get((i, k))
                if W is not None and x in W:
                    u ^= {k}
            Lv.append(u)
        # check E_x R = 0 and L^T E_x = 0
        for v in Rv:
            for i in range(m):
                s = 0
                for j in v:
                    s ^= Ex.get((i, j), 0)
                assert s == 0, ("R", fam.name, x)
        for u in Lv:
            for j in range(m):
                s = 0
                for i in u:
                    s ^= Ex.get((i, j), 0)
                assert s == 0, ("L", fam.name, x)
        if p == 0:
            res[x] = (0, True, [])
            continue
        Q = {}
        for y in fam.X:
            if y == x:
                continue
            Ey = Emat(fam, lab, y)
            q = [[0] * p for _ in range(p)]
            nz = False
            for a, u in enumerate(Lv):
                for b, v in enumerate(Rv):
                    s = 0
                    for i in u:
                        for j in v:
                            s ^= Ey.get((i, j), 0)
                    q[a][b] = s
                    nz |= bool(s)
            if nz:
                Q[y] = q
        ok = False
        for _ in range(S):
            l = {y: rnd(rng) for y in Q}
            M = [[0] * p for _ in range(p)]
            for y, q in Q.items():
                for a in range(p):
                    for b in range(p):
                        if q[a][b]:
                            M[a][b] ^= l[y]
            if det(M):
                ok = True
                break
        res[x] = (p, ok, sorted(Q))
    return res


def main():
    fn = sys.argv[1]
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9
    rng = random.Random(17)
    tot = nofail = 0
    hist = {}
    for ln, line in enumerate(open(fn)):
        if ln >= lim:
            break
        rec = json.loads(line)
        fam = Fam(rec["family"], rec.get("name", str(ln)))
        st = pm_structure(fam)
        if st is None:
            continue
        tot += 1
        lab = arcs(fam)
        res = analyse(fam, lab, rng)
        good = [x for x in res if res[x][1]]
        bad = [x for x in res if not res[x][1]]
        nofail += bool(good)
        hist[len(bad)] = hist.get(len(bad), 0) + 1
        print(f"{fam.name} ({fam.a},{fam.b}) m={fam.m} pass {len(good)}/{len(res)}; fail at "
              + ", ".join(f"x{x}(p={res[x][0]})" for x in bad), flush=True)
    print(f"SUMMARY {os.path.basename(fn)}: pm families {tot}, with a passing x {nofail}; "
          f"histogram #failing points: {dict(sorted(hist.items()))}")


if __name__ == "__main__":
    main()
