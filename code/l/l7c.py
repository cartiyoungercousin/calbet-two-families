"""Round 3 (b) Theorem L10 test: F0 generic on H = T_K u L (L = J-labels touching no o-item) with
deficiency >= 2; p_x, p_y := basis of (a 2-dim subspace of) rad F0; F1 generic on H.  By L7 the
o-items split off; inside J the both-null argument of L6 applies.  Prediction for the lowest
coefficient: prod_o N_ii(eps^0) * prod_Pi F1(px,py)Lambda(R_i) * det alpha'(F0) * det beta'(F0)."""
import sys, json, random, warnings
warnings.filterwarnings("ignore")
from collections import Counter
import numpy as np
import networkx as nx
from llib import *
from epslib import eps_expand, lowest
from l7test import label_sets, form_on
from p6det2 import sub_meet_on_K
from cert2p import nullspace_gf


def run(fam, x, y, rng):
    K, Pi, al, be, o, L, tO = label_sets(fam, x, y)
    Kl = el(K); n = fam.n; pos = {u: t for t, u in enumerate(Kl)}
    H = sorted(set(tuple(el(Q)) for Q in fam.Tset if Q & ~K == 0) | set(tuple(el(W)) for W in L))
    F0 = form_on(H, pos, n, [rnd(rng) for _ in H])
    rad = nullspace_gf(F0, n)
    if len(rad) < 2:
        return None
    vs = []
    for _ in range(2):
        v = np.zeros(n, dtype=np.int64)
        for b in rad:
            c = rnd(rng); v ^= np.array([gmul(c, int(t)) for t in b], dtype=np.int64)
        vs.append([int(t) for t in v])
    px, py = vs
    phi, V, _, _ = phi_K(fam, K, rng, P={x: px, y: py})
    F1 = rand_alt(n, rng)   # full support: F(eps) generic for eps != 0

    def mf(eps):
        F = F0 ^ np.array([[gmul(eps, int(v)) for v in rw] for rw in F1], dtype=np.int64)
        return M_of(fam, phi, F, V)
    coef = eps_expand(mf, fam.m, rng)
    order, lead = lowest(coef)
    M0 = M_of(fam, phi, F0, V)
    pred = 1
    for i in o: pred = gmul(pred, int(M0[i, i]))
    f1 = 0
    for i in range(n):
        for j in range(n):
            f1 ^= gmul(gmul(px[i], int(F1[i, j])), py[j])
    for i in Pi:
        R = el(fam.Xm & ~(fam.items[i][0] | fam.items[i][1]))
        r, s = pos[R[0]], pos[R[1]]
        pred = gmul(pred, gmul(f1, gmul(px[r], py[s]) ^ gmul(px[s], py[r])))
    ali = [(fam.items[i][0] & ~(1 << x), fam.items[i][1] & ~(1 << y)) for i in al]
    bei = [(fam.items[i][0] & ~(1 << y), fam.items[i][1] & ~(1 << x)) for i in be]
    da = gdet(sub_meet_on_K(ali, K, F0, pos, px, py, fam.Nmax)) if ali else 1
    db = gdet(sub_meet_on_K(bei, K, F0, pos, px, py, fam.Nmax)) if bei else 1
    return dict(order=order, Pi=len(Pi), lead=lead, pred=gmul(pred, gmul(da, db)))


if __name__ == "__main__":
    rng = random.Random(81); agg = Counter(); lim = int(sys.argv[1]); out = open(sys.argv[2], "a")
    for p in sys.argv[3:]:
        for ln, l in enumerate(open(p)):
            if ln >= lim: break
            r = json.loads(l)
            fam = Fam([(bm(A), bm(B)) for A, B in r["items"]])
            if fam.e != 2 or fam.m > 90: continue
            fam_ok = False
            for P in fam.Tset:
                x, y = el(P)
                res = run(fam, x, y, rng)
                if res is None:
                    agg["no 2-dim radical"] += 1; continue
                agg[("order==|Pi|", res["order"] == res["Pi"])] += 1
                agg[("lead==pred", res["lead"] == res["pred"])] += 1
                agg[("lead!=0", res["lead"] != 0)] += 1
                fam_ok |= res["lead"] != 0 and res["lead"] == res["pred"]
            agg[("family certified by L10", fam_ok)] += 1
            out.write(json.dumps({"file": p.split("/")[-1], "line": ln, "L10": fam_ok}) + "\n"); out.flush()
        print(p, dict(sorted(agg.items(), key=str)), flush=True)
