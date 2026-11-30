"""Agent L: Theorem L7 test = generalised L1 (support H = T_K u L, L = K-pairs labelling arcs inside J
but no arc touching an o-item) + both-null degeneration inside H.

For pair-out K = X - P, P = {x,y}:
  (a) generic F on H: det N^H_K != 0 ?
  (b) both-null: F0 random in S(p) = {F on H : F p_x = F p_y = 0}, F1 generic on H; lowest
      eps-coefficient of det; compare with prod_o diag(eps^0) * prod_Pi F1(px,py)Lambda * det alpha' * det beta'
      (alpha', beta' meet matrices with G = F0 on K, kernel <px,py>)."""
import sys, json, random, warnings
warnings.filterwarnings("ignore")
from collections import Counter
import numpy as np
from llib import *
from epslib import eps_expand, lowest
from p6det2 import classes, sub_meet_on_K
from cert2p import nullspace_gf


def label_sets(fam, x, y):
    P = (1 << x) | (1 << y); K = fam.Xm & ~P
    Pi, al, be, o = classes(fam, x, y)
    J = set(Pi + al + be); oset = set(o)
    inJ, touch_o = set(), set()
    for i, (A, _) in enumerate(fam.items):
        for j, (_, B) in enumerate(fam.items):
            if i == j: continue
            W = A & B
            if pc(W) != 2 or W & ~K: continue
            if i in oset or j in oset: touch_o.add(W)
            elif i in J and j in J: inJ.add(W)
    return K, Pi, al, be, o, inJ - touch_o, touch_o


def form_on(H, pos, n, vals):
    F = np.zeros((n, n), dtype=np.int64)
    for (u, w), v in zip(H, vals):
        F[pos[u], pos[w]] = F[pos[w], pos[u]] = v
    return F


def run(fam, x, y, rng):
    K, Pi, al, be, o, L, tO = label_sets(fam, x, y)
    Kl = el(K); n = fam.n; pos = {u: t for t, u in enumerate(Kl)}
    H = sorted(set(tuple(el(Q)) for Q in fam.Tset if Q & ~K == 0) | set(tuple(el(W)) for W in L))
    out = {"H": len(H), "L": len(L), "Pi": len(Pi), "o": len(o)}
    # (a) generic on H
    px = [rnd(rng) for _ in Kl]; py = [rnd(rng) for _ in Kl]
    phi, V, _, _ = phi_K(fam, K, rng, P={x: px, y: py})
    Fg = form_on(H, pos, n, [rnd(rng) for _ in H])
    out["NH"] = gdet(M_of(fam, phi, Fg, V)) != 0
    # (b) S(p): linear conditions sum_w F[u,w] p(w) = 0 for each u, for p = px, py
    rows = []
    for p in (px, py):
        for u in range(n):
            row = [0] * len(H)
            for k, (a, b) in enumerate(H):
                if pos[a] == u: row[k] = p[pos[b]]
                elif pos[b] == u: row[k] = p[pos[a]]
            rows.append(row)
    basis = nullspace_gf(np.array(rows, dtype=np.int64), len(H))
    out["dimS"] = len(basis)
    if not basis:
        out["order"] = None; return out
    vals = np.zeros(len(H), dtype=np.int64)
    for bv in basis:
        c = rnd(rng); vals ^= np.array([gmul(c, int(t)) for t in bv], dtype=np.int64)
    F0 = form_on(H, pos, n, [int(v) for v in vals])
    F1 = form_on(H, pos, n, [rnd(rng) for _ in H])

    def mf(eps):
        F = F0 ^ np.array([[gmul(eps, int(v)) for v in r] for r in F1], dtype=np.int64)
        return M_of(fam, phi, F, V)
    coef = eps_expand(mf, fam.m, rng)
    order, lead = lowest(coef)
    out["order"] = order
    # prediction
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
    out.update(lead=lead, pred=gmul(pred, gmul(da, db)), da=da != 0, db=db != 0)
    return out


if __name__ == "__main__":
    rng = random.Random(31); agg = Counter(); lim = int(sys.argv[1])
    for p in sys.argv[2:]:
        cnt = 0
        for l in open(p):
            r = json.loads(l)
            fam = Fam([(bm(A), bm(B)) for A, B in r["items"]])
            if fam.e != 2 or fam.m > 100: continue
            deg, comps = tgraph_info(fam)
            for P in fam.Tset:
                x, y = el(P)
                if sum(1 for Q in fam.Tset if Q & P) != 1: continue   # P a K2 component (pair-out)
                res = run(fam, x, y, rng)
                agg[("NH generic nonzero", res["NH"])] += 1
                agg[("dimS>0", res["dimS"] > 0)] += 1
                if res.get("order") is not None:
                    agg[("order==|Pi|", res["order"] == res["Pi"])] += 1
                    agg[("lead==pred", res["lead"] == res["pred"])] += 1
                    agg[("lead!=0", res["lead"] != 0)] += 1
                    agg[("alpha',beta' nonzero", res["da"] and res["db"])] += 1
                cnt += 1
            if cnt >= lim: break
        print(p, dict(sorted(agg.items(), key=str)), flush=True)
