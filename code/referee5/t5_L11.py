"""Lemma L11 (one-sided push-out with free completion).
(1) Rank of iota_F : Lambda^a(k^n) -> Lambda^{a-2} in char 2 vs f(a,b) (the A-side rank bound).
(2) <iota_F phi(A_i), phi(B_j)> equals the literal (G3) entry (own exterior algebra vs referee-4).
(3) Transfer: if det[<iota_F phi(A*_i), phi(B'_j)>] != 0 for SOME b-sets B'_j (no validity), then the
    c-vectors iota_F phi_eps(A_i) of the original family are independent at phi_eps(y) = sum eps^(k-1) phi(t_k).
    Same with A and B exchanged, using v_j = (iota_F)^T phi(B_j) in (Lambda^a)^*.
Usage: py t5_L11.py seed secs"""
import sys, time, json, random
from itertools import combinations
from collections import defaultdict
from r5lib import *

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
secs = float(sys.argv[2]) if len(sys.argv) > 2 else 60
rng = random.Random(seed)
st = defaultdict(int)


def minors(vecs, n, k):
    """coefficients of v_1 ^ ... ^ v_k in the basis e_I, I in combinations(range(n), k)"""
    out = []
    for I in combinations(range(n), k):
        out.append(det([[v[r] for v in vecs] for r in I]) if k else 1)
    return out


def iota_vec(vecs, F, n):
    """iota_F(v_1 ^ ... ^ v_a) in Lambda^{a-2} (char 2): sum over pairs p<q of F(v_p, v_q) * wedge(rest)"""
    a = len(vecs)
    tot = None
    for p, q in combinations(range(a), 2):
        fpq = 0
        for r in range(n):
            if vecs[p][r]:
                s = 0
                for c in range(n):
                    if F[r][c] and vecs[q][c]:
                        s ^= mul(F[r][c], vecs[q][c])
                fpq ^= mul(vecs[p][r], s)
        if not fpq:
            continue
        rest = [vecs[k] for k in range(a) if k not in (p, q)]
        mv = minors(rest, n, a - 2)
        mv = [mul(fpq, x) for x in mv]
        tot = mv if tot is None else [x ^ y for x, y in zip(tot, mv)]
    return tot if tot is not None else [0] * binom(n, a - 2)


def pair(c, bvecs, n, a):
    """<c, w_B> with c in Lambda^{a-2}, w_B = wedge of b vectors, pairing into Lambda^n (char 2)."""
    s = 0
    idx = list(combinations(range(n), a - 2))
    mb = {}
    for k, I in enumerate(idx):
        if not c[k]:
            continue
        comp = [r for r in range(n) if r not in I]
        d = det([[v[r] for v in bvecs] for r in comp])
        s ^= mul(c[k], d)
    return s


def iotaT_vec(bvecs, F, n, a):
    """v(e_I) = <iota_F e_I, phi(B)> for I in combinations(range(n), a)"""
    out = []
    E = [[1 if r == c else 0 for r in range(n)] for c in range(n)]
    for I in combinations(range(n), a):
        c = iota_vec([E[i] for i in I], F, n)
        out.append(pair(c, bvecs, n, a))
    return out


def randF(n):
    F = [[0] * n for _ in range(n)]
    for r in range(n):
        for c in range(r + 1, n):
            F[r][c] = F[c][r] = rnd(rng)
    return F


# (1) rank of iota_F
E = None
for a, b in ((3, 3), (4, 4), (4, 5), (3, 5), (4, 6), (5, 5)):
    n = a + b - 2
    F = randF(n)
    Ev = [[1 if r == c else 0 for r in range(n)] for c in range(n)]
    rows = [iota_vec([Ev[i] for i in I], F, n) for I in combinations(range(n), a)]
    print("rank iota_F", (a, b), "n", n, "rank", rank(rows), "f", f_ab(a, b), "dim Lambda^{a-2}", binom(n, a - 2))

t0 = time.time()


def rand_valid(a, b, e):
    n = a + b - 2
    N = n + e
    for _ in range(40):
        E = random_graph(N, rng, rng.choice(["random", "pmx", "partial"]))
        items = gen_family(a, b, N, E, rng, tries=800, mmax=rng.randrange(3, 10))
        fam = Fam(items)
        if len(items) >= 3 and valid(fam) and fam.N == N:
            return fam
    return None


while time.time() - t0 < secs:
    a, b = rng.choice([(3, 4), (3, 3), (4, 4), (3, 5)])
    e = rng.choice([2, 3])
    fam = rand_valid(a, b, e)
    if fam is None:
        continue
    n = fam.n
    F = randF(n)
    X = fam.X
    y = rng.choice(X)
    order = [u for u in X if u != y]
    rng.shuffle(order)
    phi = {u: [rnd(rng) for _ in range(n)] for u in X}

    def push(S):
        if y not in S:
            return S
        t = next(t for t in order if t not in S)
        return (S - {y}) | {t}
    eps = rnd(rng)
    vec = [0] * n
    cc = 1
    for t in order:
        vec = [vec[r] ^ mul(cc, phi[t][r]) for r in range(n)]
        cc = mul(cc, eps)
    phie = dict(phi)
    phie[y] = vec
    # (2) pairing vs literal (G3)
    if rng.random() < 0.3:
        Ml = meet_literal(fam, phi, F)
        for i in range(fam.m):
            ci = iota_vec([phi[u] for u in sorted(fam.items[i][0])], F, n)
            for j in range(fam.m):
                st["pair_tests"] += 1
                if pair(ci, [phi[u] for u in sorted(fam.items[j][1])], n, a) != Ml[i][j]:
                    st["pair_FAIL"] += 1
    for side in ("A", "B"):
        others = [u for u in X if u != y]
        if side == "A":
            Astar = [push(A) for A, B in fam.items]
            Bp = [frozenset(rng.sample(others, b)) for _ in range(fam.m)]
            C = [iota_vec([phi[u] for u in sorted(A)], F, n) for A in Astar]
            G = [[pair(C[i], [phi[u] for u in sorted(Bp[j])], n, a) for j in range(fam.m)] for i in range(fam.m)]
        else:
            Bstar = [push(B) for A, B in fam.items]
            Ap = [frozenset(rng.sample(others, a)) for _ in range(fam.m)]
            G = [[pair(iota_vec([phi[u] for u in sorted(Ap[i])], F, n), [phi[u] for u in sorted(Bstar[j])], n, a)
                  for j in range(fam.m)] for i in range(fam.m)]
        if det(G) == 0:
            st["L11_%s_testdet0" % side] += 1
            continue
        st["L11_%s_hyp" % side] += 1
        if side == "A":
            ce = [iota_vec([phie[u] for u in sorted(A)], F, n) for A, B in fam.items]
        else:
            ce = [iotaT_vec([phie[u] for u in sorted(B)], F, n, a) for A, B in fam.items]
        if rank(ce) != fam.m:
            st["L11_%s_FAIL" % side] += 1
        if fam.m > f_ab(a, b):
            st["m_gt_f?!"] += 1
st["secs"] = round(time.time() - t0)
print(json.dumps(st))
