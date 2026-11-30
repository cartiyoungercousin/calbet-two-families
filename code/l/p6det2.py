"""Agent L: 'both-null' degeneration at a T-pair P = {x,y}, e = 2 (Theorem L6 test).

phi = [I | p_x, p_y] on K = X - P, F(eps) = F0 + eps F1 with rad F0 = <p_x, p_y> (so x, y are
F0-null), F1 generic.  For a P6-shaped family (every item in Pi, alpha, beta) the prediction is
    lowest coefficient (order |Pi|) = prod_{Pi} F1(p_x,p_y) Lambda(R_i) * det M_alpha'(F0) * det M_beta'(F0),
alpha' = {(A-x, B-y)}, beta' = {(A-y, B-x)} on K with kernel W0 = <p_x,p_y> (Lemma J1 on K)."""
import sys, json, random, warnings
warnings.filterwarnings("ignore")
import numpy as np
from llib import *
from epslib import eps_expand, lowest


def null_pair_form(n, px, py, rng):
    """alternating F0 on k^n with radical containing px, py (generic otherwise)."""
    for r in range(n):
        for s in range(r + 1, n):
            d = gmul(px[r], py[s]) ^ gmul(px[s], py[r])
            if d:
                break
        if d:
            break
    idd = ginv(d)
    # inverse of [[px r, py r],[px s, py s]] (char 2)
    ax = np.zeros(n, dtype=np.int64); ay = np.zeros(n, dtype=np.int64)
    ax[r] = gmul(py[s], idd); ax[s] = gmul(py[r], idd)
    ay[r] = gmul(px[s], idd); ay[s] = gmul(px[r], idd)
    Q = np.eye(n, dtype=np.int64)
    for i in range(n):
        for j in range(n):
            Q[i, j] ^= gmul(px[i], ax[j]) ^ gmul(py[i], ay[j])
    A = rand_alt(n, rng)
    F0 = gmatmul(gmatmul(Q.T.copy(), A), Q)
    assert not gmatmul(F0, np.array(px, dtype=np.int64).reshape(n, 1)).any()
    assert not gmatmul(F0, np.array(py, dtype=np.int64).reshape(n, 1)).any()
    return F0


def classes(fam, x, y):
    Pi, al, be, o = [], [], [], []
    for i, (A, B) in enumerate(fam.items):
        T = A & B
        if T == (1 << x) | (1 << y):
            Pi.append(i)
        elif (A >> x) & 1 and (B >> y) & 1 and not (T >> x) & 1 and not (T >> y) & 1:
            al.append(i)
        elif (A >> y) & 1 and (B >> x) & 1 and not (T >> x) & 1 and not (T >> y) & 1:
            be.append(i)
        else:
            o.append(i)
    return Pi, al, be, o


def sub_meet_on_K(items, K, F0, pos, px, py, Nmax):
    """J1 meet matrix of items (subsets of K) with G = F0 on K and kernel W0 = <px,py> in k^K."""
    G = np.zeros((Nmax, Nmax), dtype=np.int64)
    Kl = el(K)
    for u in Kl:
        for w in Kl:
            G[u, w] = F0[pos[u], pos[w]]
    V = np.zeros((Nmax, 2), dtype=np.int64)
    for u in Kl:
        V[u, 0] = px[pos[u]]; V[u, 1] = py[pos[u]]
    Am = np.array([A for A, B in items], dtype=np.int64); Bm = np.array([B for A, B in items], dtype=np.int64)
    return meet_J1(Am, Bm, G, V, K)


def test_family(fam, x, y, rng):
    P = (1 << x) | (1 << y)
    K = fam.Xm & ~P
    Kl = el(K); n = fam.n
    px = [rnd(rng) for _ in Kl]; py = [rnd(rng) for _ in Kl]
    phi, V, pos, O = phi_K(fam, K, rng, P={x: px, y: py})
    F0 = null_pair_form(n, px, py, rng)
    F1 = rand_alt(n, rng)

    def mf(eps):
        F = F0.copy()
        for i in range(n):
            for j in range(n):
                F[i, j] ^= gmul(eps, int(F1[i, j]))
        return M_of(fam, phi, F, V)
    coef = eps_expand(mf, fam.m, rng)
    order, lead = lowest(coef)
    Pi, al, be, o = classes(fam, x, y)
    pred = 1
    f1 = 0
    for i in range(n):
        for j in range(n):
            f1 ^= gmul(gmul(px[i], int(F1[i, j])), py[j])
    for i in Pi:
        R = el(fam.Xm & ~(fam.items[i][0] | fam.items[i][1]))
        r, s = pos[R[0]], pos[R[1]]
        lam = gmul(px[r], py[s]) ^ gmul(px[s], py[r])
        pred = gmul(pred, gmul(f1, lam))
    ali = [(A & ~(1 << x), B & ~(1 << y)) for A, B in (fam.items[i] for i in al)]
    bei = [(A & ~(1 << y), B & ~(1 << x)) for A, B in (fam.items[i] for i in be)]
    da = gdet(sub_meet_on_K(ali, K, F0, pos, px, py, fam.Nmax)) if ali else 1
    db = gdet(sub_meet_on_K(bei, K, F0, pos, px, py, fam.Nmax)) if bei else 1
    pred = gmul(pred, gmul(da, db))
    return {"order": order, "lead": lead, "Pi": len(Pi), "al": len(al), "be": len(be), "o": len(o),
            "pred": pred, "da": da, "db": db}


if __name__ == "__main__":
    from collections import Counter
    rng = random.Random(17)
    agg = Counter()
    lim = int(sys.argv[1])
    for p in sys.argv[2:]:
        cnt = 0
        for l in open(p):
            r = json.loads(l)
            fam0 = Fam([(bm(A), bm(B)) for A, B in r["items"]])
            if fam0.e != 2:
                continue
            for P in fam0.Tset:
                x, y = el(P)
                Pi, al, be, o = classes(fam0, x, y)
                sub = [fam0.items[i] for i in Pi + al + be]
                if len(sub) < 2:
                    continue
                fam = Fam(sub)
                if fam.N != fam0.N:
                    continue          # P6-shaped subfamily must still live on all of X
                res = test_family(fam, x, y, rng)
                agg[("order==|Pi|", res["order"] == res["Pi"])] += 1
                agg[("lead==pred", res["lead"] == res["pred"])] += 1
                agg[("lead!=0", res["lead"] != 0)] += 1
                cnt += 1
                if cnt >= lim:
                    break
            if cnt >= lim:
                break
        print(p, dict(agg), flush=True)
