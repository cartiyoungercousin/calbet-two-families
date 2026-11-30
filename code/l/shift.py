"""Agent L: soft merge = det-level shift (Lemma L8) and the push-out chain (e -> e-1).

Soft merge phi(y) = phi(t) + eps*d.  Claim: det M(F)(eps) = eps^N (det M(s F) + O(eps)) where
s = s_{y->t} replaces y by t in every set containing y but not t, and by a fresh generic point
(renamed y) otherwise; N = #{sets A_i, B_j containing both y and t}.
Push-out along an order t_1, t_2, ...: y in a set S is replaced by the first t_k not in S; after
all targets y disappears, giving F* on X - y (excess e-1) with det M(F) != 0 <= det M(F*) != 0."""
import sys, json, random, warnings
warnings.filterwarnings("ignore")
from collections import Counter
import numpy as np
from llib import *
from epslib import eps_expand, lowest


def shift_items(items, y, t):
    out = []
    for A, B in items:
        def s(S):
            if (S >> y) & 1 and not (S >> t) & 1:
                return (S & ~(1 << y)) | (1 << t)
            return S
        out.append((s(A), s(B)))
    return out


def pushout(items, y, order):
    out = []
    for A, B in items:
        def s(S):
            if not (S >> y) & 1:
                return S
            for t in order:
                if not (S >> t) & 1:
                    return (S & ~(1 << y)) | (1 << t)
            raise ValueError
        out.append((s(A), s(B)))
    return out


def det_generic_any(items, n, rng, tries=2):
    """generic det of the literal (G3) matrix for an arbitrary list of (A,B) (sizes a, b), no validity
    assumed: phi = [I|P] on a random n-set of the union, F generic."""
    fam = Fam(items)
    if fam.N < n:
        return 0
    for _ in range(tries):
        K = bm(rng.sample(fam.X, n))
        phi, V, pos, O = phi_K(fam, K, rng)
        F = rand_alt(n, rng)
        d = gdet(M_of(fam, phi, F, V))
        if d:
            return d
    return 0


def check_soft(fam, y, t, rng):
    """exact eps-expansion of the soft merge vs det M(shift)."""
    K = None
    for _ in range(100):
        cand = rng.sample([u for u in fam.X if u != y], fam.n)
        if t in cand:
            K = bm(cand); break
    Kl = el(K); pos = {u: i for i, u in enumerate(Kl)}; n = fam.n
    O = [z for z in fam.X if not (K >> z) & 1]
    P = {z: [rnd(rng) for _ in Kl] for z in O}
    d = [rnd(rng) for _ in Kl]
    F = rand_alt(n, rng)

    def mf(eps):
        P2 = dict(P)
        P2[y] = [(1 if u == t else 0) ^ gmul(eps, d[pos[u]]) for u in Kl]
        phi, V, _, _ = phi_K(fam, K, rng, P=P2)
        return M_of(fam, phi, F, V)
    coef = eps_expand(mf, 2 * fam.m, rng)
    order, lead = lowest(coef)
    N = sum(1 for A, B in fam.items for S in (A, B) if (S >> y) & 1 and (S >> t) & 1)
    s_items = shift_items(fam.items, y, t)
    fs = Fam(s_items)
    # same point: y now carries d
    P3 = dict(P); P3[y] = d
    if fs.N == fam.N:
        phi, V, _, _ = phi_K(fs, K, rng, P={z: P3[z] for z in O if (fs.Xm >> z) & 1})
        ds = gdet(M_of(fs, phi, F, V))
    else:
        ds = None
    return order, N, lead, ds


if __name__ == "__main__":
    rng = random.Random(5); agg = Counter()
    mode = sys.argv[1]; lim = int(sys.argv[2])
    for p in sys.argv[3:]:
        cnt = 0
        for l in open(p):
            r = json.loads(l)
            fam = Fam([(bm(A), bm(B)) for A, B in r["items"]])
            if fam.m > 70: continue
            if mode == "soft":
                for P in fam.Tset[:2]:
                    y, t = el(P)
                    order, N, lead, ds = check_soft(fam, y, t, rng)
                    agg[("order==N", order == N)] += 1
                    agg[("lead==det M(shift)", lead == ds)] += 1
                    agg[("lead!=0", lead != 0)] += 1
            else:   # pushout chain: y a T-point, order = partner first, then random
                for y in rng.sample(fam.X, 3):
                    partner = [u for P in fam.Tset if (P >> y) & 1 for u in el(P) if u != y]
                    rest = [u for u in fam.X if u != y and u not in partner]
                    rng.shuffle(rest)
                    star = pushout(fam.items, y, partner + rest)
                    fsx = Fam(star)
                    ok = det_generic_any(star, fam.n, rng) != 0
                    dup = len(set(star)) < len(star)
                    agg[("F* det nonzero", ok)] += 1
                    agg[("F* valid", valid(star) if not dup else False)] += 1
                    agg[("F* has duplicate items", dup)] += 1
                    agg[("F* all |T|=2", all(pc(A & B) == 2 for A, B in star))] += 1
            cnt += 1
            if cnt >= lim: break
        print(p, dict(sorted(agg.items(), key=str)), flush=True)
