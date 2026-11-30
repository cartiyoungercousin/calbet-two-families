"""Item K: Lemma K1, Theorem-D vertex-cover cuts, Schur form, Lemma K3 -- on own strong-valid PM
families (random, concentrated at one pair, truncated).  Usage: py t1_K.py seed budget_seconds"""
import sys, time, json, random
from r5lib import *

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
budget = float(sys.argv[2]) if len(sys.argv) > 2 else 150
rng = random.Random(seed)
t0 = time.time()
st = {k: 0 for k in ["fams", "K1_tests", "K1_tri_fail", "K1_Hdet0", "K1_litdet0", "K1_notZ",
                     "cut_tests", "cut_TaHd_overlap", "cut_D0cyclic", "cut_M0det0", "cut_epsfail",
                     "cut_eps_tests", "cut_bound_viol",
                     "schur_tests", "schur_fail", "K3_cfg", "K3_hyp", "K3_hyp_det0", "K3_coef_not1",
                     "K3_nohyp", "K3_nohyp_det0", "m0_xcheck", "m0_xcheck_fail"]}
TYPES = [(4, 5), (5, 6), (4, 7), (5, 8), (6, 7)]
CANDS = {}


def cands(a, b):
    if (a, b) not in CANDS:
        CANDS[(a, b)] = pm_candidates(a, b, a + b - 1)
    return CANDS[(a, b)]


def make_family(a, b):
    N = a + b - 1
    mode = rng.choice(["uniform", "concP", "hardP", "trunc"])
    P0 = fs(0, 1)
    if mode == "uniform":
        it = greedy_pm(a, b, rng, cand=cands(a, b))
    elif mode == "concP":   # many Pi items first
        it = greedy_pm(a, b, rng, cand=cands(a, b),
                       order_key=lambda t, r: (0 if (t[0] & t[1]) == P0 else 1) + r.random())
    elif mode == "hardP":   # alpha/beta of P0 first (big M_0)
        def key(t, r):
            A, B = t
            c = 1
            if (0 in A and 1 in B and 1 not in A and 0 not in B) or (1 in A and 0 in B and 0 not in A and 1 not in B):
                c = 0
            if (A & B) == P0:
                c = 0.5
            return c + r.random()
        it = greedy_pm(a, b, rng, cand=cands(a, b), order_key=key)
    else:
        it = greedy_pm(a, b, rng, cand=cands(a, b), mmax=rng.randrange(6, 40))
    return it, mode


def min_vertex_cover(L, Rr, arcs):
    """Koenig: bipartite L -> Rr, arcs list of (l, r). returns a minimum vertex cover (set)."""
    adj = {l: [] for l in L}
    for l, r in arcs:
        adj[l].append(r)
    match_r = {}

    def aug(l, seen):
        for r in adj[l]:
            if r in seen:
                continue
            seen.add(r)
            if r not in match_r or aug(match_r[r], seen):
                match_r[r] = l
                return True
        return False

    for l in L:
        aug(l, set())
    match_l = {l: r for r, l in match_r.items()}
    # Koenig: Z = vertices reachable from unmatched L by alternating paths
    ZL, ZR = set(), set()
    stack = [l for l in L if l not in match_l]
    ZL |= set(stack)
    while stack:
        l = stack.pop()
        for r in adj[l]:
            if r not in ZR:
                ZR.add(r)
                l2 = match_r.get(r)
                if l2 is not None and l2 not in ZL:
                    ZL.add(l2)
                    stack.append(l2)
    cover = (set(L) - ZL) | ZR
    assert len(cover) == len(match_r)
    for l, r in arcs:
        assert l in cover or r in cover
    return cover


def schur_det(items, x, ap, beta, N):
    M, hard, cl = M0_own(items, x, ap, beta, N)
    pos = {i: k for k, i in enumerate(hard)}
    Pi = [i for i in hard if cl[i] == "Pi"]
    al = [i for i in hard if cl[i] == "al"]
    be = [i for i in hard if cl[i] == "be"]
    if not Pi:
        return None
    def blk(R, C):
        return [[M[pos[r]][pos[c]] for c in C] for r in R]
    Xa = blk(Pi, al)
    Xa = [[mul(Xa[r][c], inv(beta[items[al[c]][0] & items[al[c]][1]])) for c in range(len(al))] for r in range(len(Pi))]
    Xb = blk(be, Pi)
    Xb = [[mul(Xb[r][c], inv(beta[items[be[r]][0] & items[be[r]][1]])) for c in range(len(Pi))] for r in range(len(be))]
    Y = blk(Pi + al, Pi + be)
    left = [[(1 if r == c else 0) for c in range(len(Pi))] + Xa[r] for r in range(len(Pi))]
    right = [[(1 if r == c else 0) for c in range(len(Pi))] for r in range(len(Pi))] + Xb
    def mm(A, B):
        return [[_dot(A[r], [B[k][c] for k in range(len(B))]) for c in range(len(B[0]))] for r in range(len(A))]
    S = mm(mm(left, Y), right)
    pre = 1
    for i in al + be:
        pre = mul(pre, beta[items[i][0] & items[i][1]])
    return det(M), mul(pre, det(S))


def _dot(u, w):
    s = 0
    for a_, b_ in zip(u, w):
        if a_ and b_:
            s ^= mul(a_, b_)
    return s


def K1_test(items, N, P, xp):
    x = xp ^ 1
    beta = {Q: rnd(rng) for Q in pm_of(N) if Q != P}
    h = {}
    for Q in beta:
        q, qb = sorted(Q)
        for e in (Q, fs(xp, q), fs(xp, qb)):
            h[e] = h.get(e, 0) ^ beta[Q]
    if not zsums(N, h):
        st["K1_notZ"] += 1
    Fp = [it for it in items if (it[0] & it[1]) != P]
    if not Fp:
        return
    st["K1_tests"] += 1
    H = H_own(Fp, h)
    arcs = {i: [j for j in range(len(Fp)) if j != i and H[i][j]] for i in range(len(Fp))}
    if not acyclic(list(range(len(Fp))), arcs):
        st["K1_tri_fail"] += 1
    if det(H) == 0:
        st["K1_Hdet0"] += 1
    if rng.random() < 0.15 and len(Fp) <= 60:
        if literal_det_from_h(Fp, N, h, rng) == 0:
            st["K1_litdet0"] += 1


def cut_test(items, N, x):
    xp = x ^ 1
    P = fs(x, xp)
    cl = classes_pm(items, x)
    hard = [i for i in range(len(items)) if cl[i] != "o"]
    if not any(cl[i] == "Pi" for i in hard):
        return
    f = f_ab(len(items[0][0]), len(items[0][1]))
    K = [w for w in range(N) if w not in P]
    w0 = rng.choice(K)
    arcs = []
    for i in hard:
        for j in hard:
            if i != j:
                W = items[i][0] & items[j][1]
                if W == fs(x, w0):
                    arcs.append((i, j))
    tails = set(i for i, j in arcs)
    heads = set(j for i, j in arcs)
    st["cut_tests"] += 1
    if tails & heads:
        st["cut_TaHd_overlap"] += 1
        return
    R = min_vertex_cover(sorted(tails), sorted(heads), arcs)
    sub = [items[i] for i in range(len(items)) if i not in R]
    if len(sub) > f + 0 and len(items) - len(R) > f:
        st["cut_bound_viol"] += 1
    cl2 = classes_pm(sub, x)
    hard2 = [i for i in range(len(sub)) if cl2[i] != "o"]
    # D_0(x, w0) on sub: b-arcs Pi->al, be->Pi (x'-labels); a-arcs labelled {x, w0}
    D = {i: [] for i in hard2}
    for i in hard2:
        for j in hard2:
            if i == j:
                continue
            W = sub[i][0] & sub[j][1]
            if len(W) != 2:
                continue
            if xp in W and (cl2[i], cl2[j]) in (("Pi", "al"), ("be", "Pi")):
                D[i].append(j)
            if W == fs(x, w0):
                D[i].append(j)
    if not acyclic(hard2, D):
        st["cut_D0cyclic"] += 1
        return
    ap = {w: (1 if w == w0 else 0) for w in K}
    beta = {Q: rnd(rng) for Q in pm_of(N) if Q != P}
    M, _, _ = M0_own(sub, x, ap, beta, N)
    if det(M) == 0:
        st["cut_M0det0"] += 1
    if len(sub) <= 45 and rng.random() < 0.3:
        # Theorem D' lowest coefficient via own H(h_eps) at a' = e_w0
        npi = sum(1 for c in cl2 if c == "Pi")
        pol = eps_poly(lambda e: det(H_own(sub, h_eps_own(N, x, e, ap, beta))), len(sub), rng)
        st["cut_eps_tests"] += 1
        if low_order(pol) != npi:
            st["cut_epsfail"] += 1


def K3_test(items, N, x):
    xp = x ^ 1
    P = fs(x, xp)
    cl = classes_pm(items, x)
    Pis = [i for i in range(len(items)) if cl[i] == "Pi"]
    ab = [i for i in range(len(items)) if cl[i] in ("al", "be")]
    for p in Pis[:3]:
        cfg = [items[p]] + [items[i] for i in ab]
        clc = classes_pm(cfg, x)
        Ap, Bp = cfg[0]
        rp = (set(range(N)) - (Ap | Bp))
        (rp,) = rp
        hyp = True
        for i in range(1, len(cfg)):
            if clc[i] != "al":
                continue
            for j in range(1, len(cfg)):
                if clc[j] == "be" and (cfg[i][0] & cfg[j][1]) == fs(x, rp):
                    hyp = False
        st["K3_cfg"] += 1
        K = [w for w in range(N) if w not in P]
        beta = {Q: rnd(rng) for Q in pm_of(N) if Q != P}
        ap = {w: (1 if w == rp else 0) for w in K}
        M, hard, _ = M0_own(cfg, x, ap, beta, N)
        pre = 1
        for i in hard[1:]:
            pre = mul(pre, beta[cfg[i][0] & cfg[i][1]])
        coef = mul(det(M), inv(pre))    # = c_{r_p} at this beta (S is 1x1, linear in a')
        nz = False
        for _ in range(3):
            ap2, beta2 = rand_ab(N, P, rng)
            if det(M0_own(cfg, x, ap2, beta2, N)[0]):
                nz = True
                break
        if hyp:
            st["K3_hyp"] += 1
            if coef != 1:
                st["K3_coef_not1"] += 1
            if not nz:
                st["K3_hyp_det0"] += 1
        else:
            st["K3_nohyp"] += 1
            if not nz:
                st["K3_nohyp_det0"] += 1


while time.time() - t0 < budget:
    a, b = rng.choice(TYPES)
    N = a + b - 1
    items, mode = make_family(a, b)
    PMset = set(pm_of(N))
    assert strong_valid(items, PMset)
    if all(any((A & B) == Q for A, B in items) for Q in PMset):
        assert valid(Fam(items))
    st["fams"] += 1
    for Q in pm_of(N):
        for xp in sorted(Q):
            K1_test(items, N, Q, xp)
    for x in rng.sample(range(N), min(4, N)):
        cut_test(items, N, x)
        K3_test(items, N, x)
        P = fs(x, x ^ 1)
        ap, beta = rand_ab(N, P, rng)
        r = schur_det(items, x, ap, beta, N)
        if r is not None:
            st["schur_tests"] += 1
            if r[0] != r[1]:
                st["schur_fail"] += 1
        if rng.random() < 0.1:
            import itools
            fam = Fam(items)
            try:
                M1, h1, _ = itools.M0(fam, x, ap, {Q: beta[Q] for Q in beta}, True)
                M2, h2, _ = M0_own(items, x, ap, beta, N)
                st["m0_xcheck"] += 1
                if det(M1) != det(M2):
                    st["m0_xcheck_fail"] += 1
            except KeyError:
                pass
st["secs"] = round(time.time() - t0)
print(json.dumps(st))
