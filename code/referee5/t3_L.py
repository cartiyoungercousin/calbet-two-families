"""Items L0, L1, L2, Prop./Thm L3, L4, L6, L7, L8, L9 on own random / adversarial families.
Usage: py t3_L.py test seed secs      (test in L0L1 L2 L3 L4 L6 L7 L8 L9)"""
import sys, time, json, random
from collections import defaultdict
from r5lib import *

test = sys.argv[1]
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
secs = float(sys.argv[3]) if len(sys.argv) > 3 else 60
rng = random.Random(seed)
t0 = time.time()
st = defaultdict(int)
EX = []


def ex(tag, obj):
    if len(EX) < 8:
        EX.append((tag, obj))


def rand_fam(types=((4, 4), (4, 5), (5, 5), (4, 6), (5, 6), (3, 5)), es=(2, 3), kinds=("pm", "pmx", "random", "partial"),
             mmax_range=(4, 60)):
    for _ in range(50):
        a, b = rng.choice(types)
        e = rng.choice(es)
        n = a + b - 2
        N = n + e
        kind = rng.choice(kinds)
        if kind == "pm" and N % 2:
            kind = "pmx"
        E = random_graph(N, rng, kind)
        items = gen_family(a, b, N, E, rng, tries=rng.choice([300, 1500, 5000]),
                           mmax=rng.randrange(*mmax_range))
        if len(items) < 3:
            continue
        fam = Fam(items)
        if not valid(fam):
            st["gen_invalid"] += 1
            continue
        return fam, kind, e
    return None, None, None


def NK_matrix(fam, K, **kw):
    phi, F, g, p = NK_phiF(fam, K, rng, **kw)
    return meet_literal(fam, phi, F), phi, F, g, p


def J_of(fam, K):
    O = set(fam.X) - set(K)
    return [i for i in range(fam.m) if (fam.items[i][0] & O) and (fam.items[i][1] & O)]


def sub(M, idx):
    return [[M[i][j] for j in idx] for i in idx]


# ------------------------------------------------------------------ L0, L1
def t_L0L1():
    while time.time() - t0 < secs:
        fam, kind, e = rand_fam()
        if fam is None:
            continue
        st["fams"] += 1
        Xs = fam.X
        for _ in range(4):
            K = sorted(rng.sample(Xs, fam.n))
            O = set(Xs) - set(K)
            M, phi, F, g, p = NK_matrix(fam, K)
            # L1 (a): W subset K => 0
            for i in range(fam.m):
                for j in range(fam.m):
                    if i != j and not (fam.W(i, j) & O):
                        st["L1_offK_entries"] += 1
                        if M[i][j]:
                            st["L1_offK_nonzero"] += 1
                            ex("L1off", (kind, fam.m))
            J = J_of(fam, K)
            prod = 1
            ok_diag = True
            for i in range(fam.m):
                if i in J:
                    continue
                if not fam.T[i] <= set(K):
                    st["L1_T_not_in_K"] += 1
                pr = plucker_R(fam, K, p, fam.R[i])
                val = mul(g.get(fam.T[i], 0), pr)
                if val != M[i][i]:
                    ok_diag = False
                prod = mul(prod, M[i][i])
            st["L1_tests"] += 1
            if not ok_diag:
                st["L1_diag_formula_fail"] += 1
            if det(M) != mul(prod, det(sub(M, J)) if J else 1):
                st["L1_fact_fail"] += 1
                ex("L1fact", (kind, fam.m))
            # L0
            Kset = set(K)
            for u in K:
                if u not in fam.U:
                    continue
                nb = [w for Q in fam.Tset if u in Q for w in Q if w != u]
                if any(w in Kset for w in nb):
                    continue
                st["L0_isolated"] += 1
                for i in range(fam.m):
                    for j in range(fam.m):
                        if u in fam.items[i][0] & fam.items[j][1] and M[i][j]:
                            st["L0_block_nonzero"] += 1
                tu = sum(1 for t in fam.T if u in t)
                ru = sum(1 for r in fam.R if u in r)
                if tu > ru:
                    st["L0_pred_zero"] += 1
                    if det(M):
                        st["L0_FAIL"] += 1
                        ex("L0", (kind, fam.m))


# ------------------------------------------------------------------ L2
def support_arcs(fam, idx, O):
    arcs = {}
    for i in idx:
        for j in idx:
            if i != j:
                W = fam.W(i, j)
                if (W & O) and len(W) <= 2:
                    arcs[(i, j)] = W
    return arcs


def t_L2():
    while time.time() - t0 < secs:
        fam, kind, e = rand_fam(es=(2, 3))
        if fam is None:
            continue
        st["fams"] += 1
        K = sorted(rng.sample(fam.X, fam.n))
        O = set(fam.X) - set(K)
        idx = list(range(fam.m))
        arcs = support_arcs(fam, idx, O)
        adj = defaultdict(list)
        for (i, j) in arcs:
            adj[i].append(j)
        comps = [c for c in sccs(idx, adj) if len(c) >= 2]
        for C in comps:
            Cs = set(C)
            carcs = {k: W for k, W in arcs.items() if k[0] in Cs and k[1] in Cs}
            labs = set()
            for W in carcs.values():
                if len(W) == 2 and len(W & O) == 1:
                    (z,) = W & O
                    (u,) = W - O
                    labs.add((z, u))
            zs = sorted(set(z for z, u in labs))
            if not zs:
                continue
            for trial in range(3):
                piv = rng.choice(zs)
                kappa = set((z, u) for z, u in labs if z == piv)
                kappa |= set(l for l in labs if rng.random() < 0.2)
                rest = {i: [] for i in C}
                for (i, j), W in carcs.items():
                    killed = False
                    if len(W) == 2 and len(W & O) == 1:
                        (z,) = W & O
                        (u,) = W - O
                        killed = (z, u) in kappa
                    if not killed:
                        rest[i].append(j)
                if not acyclic(C, rest):
                    st["L2_hyp_acyclic_no"] += 1
                    continue
                # special point
                Kidx = {k: r for r, k in enumerate(K)}
                phi0, F, g, _ = NK_phiF(fam, K, rng)
                p = {}
                for z in O:
                    rows = [F[Kidx[u]] for (zz, u) in kappa if zz == z]
                    if rows:
                        B = nullspace(rows, fam.n)
                        vec = [0] * fam.n
                        for bvec in B:
                            c = rnd(rng)
                            vec = [vv ^ mul(c, bb) for vv, bb in zip(vec, bvec)]
                    else:
                        vec = [rnd(rng) for _ in range(fam.n)]
                    p[z] = vec
                phi, F, g, p = NK_phiF(fam, K, rng, g=g, p=p)
                M = meet_literal(fam, phi, F)
                st["L2_hyp"] += 1
                # killed entries must vanish; non-support entries must vanish
                for (i, j), W in carcs.items():
                    if len(W) == 2 and len(W & O) == 1:
                        (z,) = W & O
                        (u,) = W - O
                        if (z, u) in kappa and M[i][j]:
                            st["L2_killed_nonzero"] += 1
                for i in C:
                    for j in C:
                        if i != j and (i, j) not in carcs and M[i][j]:
                            st["L2_offsupport_nonzero"] += 1
                diag = [M[i][i] for i in C]
                if all(diag):
                    st["L2_diag_ok"] += 1
                    pr = 1
                    for d in diag:
                        pr = mul(pr, d)
                    dC = det(sub(M, C))
                    if dC != pr:
                        st["L2_tri_FAIL"] += 1
                        ex("L2", (kind, fam.m))
                    if dC == 0:
                        st["L2_det0_FAIL"] += 1


# ------------------------------------------------------------------ L3 (Prop + Thm)
def t_L3():
    while time.time() - t0 < secs:
        a, b = rng.choice([(4, 4), (3, 5), (4, 6), (5, 5), (5, 7), (6, 6), (3, 7)])
        N = a + b
        E = random_graph(N, rng, "pm")
        items = gen_family(a, b, N, E, rng, tries=rng.choice([500, 3000, 20000]), mmax=rng.randrange(5, 120))
        fam = Fam(items)
        if not valid(fam) or fam.N != N or fam.U != set(fam.X):
            continue
        st["fams"] += 1
        Q = {}
        for e_ in E:
            u, w = sorted(e_)
            Q[u], Q[w] = w, u
        for P in E:
            x, y = sorted(P)
            K = sorted(set(fam.X) - P)
            O = set(P)
            J = J_of(fam, K)
            cl = {}
            for i in range(fam.m):
                A, B = fam.items[i]
                if fam.T[i] == P:
                    cl[i] = "Pi"
                elif x in A - B and y in B - A:
                    cl[i] = "al"
                elif y in A - B and x in B - A:
                    cl[i] = "be"
                else:
                    cl[i] = "o"
            if set(J) != set(i for i in cl if cl[i] != "o"):
                st["PropL3_J_mismatch"] += 1
            M, phi, F, g, p = NK_matrix(fam, K)
            Kidx = {k: r for r, k in enumerate(K)}
            def Lam(R):
                r_, s_ = sorted(R)
                return mul(p[x][Kidx[r_]], p[y][Kidx[s_]]) ^ mul(p[x][Kidx[s_]], p[y][Kidx[r_]])
            gam = 0
            for Qp in fam.Tset:
                if Qp <= set(K):
                    gam ^= mul(g[Qp], Lam(Qp))
            def qz(z, u):
                return mul(g[frozenset((u, Q[u]))], p[z][Kidx[Q[u]]])
            # entries
            for i in J:
                for j in J:
                    A, B = fam.items[i][0], fam.items[j][1]
                    R = set(fam.X) - (A | B) if i != j else fam.R[i]
                    if i == j:
                        pred = mul(gam, Lam(fam.R[i])) if cl[i] == "Pi" else mul(g[fam.T[i]], Lam(fam.R[i]))
                    else:
                        W = A & B
                        pred = 0
                        if len(W) == 2 and W & O:
                            assert len(W & O) == 1
                            (z,) = W & O
                            (u,) = W - O
                            zp = y if z == x else x
                            Rr = set(fam.X) - ((A - W) | B)
                            if zp in Rr:
                                (s_,) = Rr - {zp}
                                pred = mul(qz(z, u), p[z][Kidx[s_]])
                            else:
                                pred = mul(qz(z, u), Lam(Rr))
                            # directions
                            dirs = {x: (("Pi", "be"), ("al", "Pi"), ("al", "be")), y: (("Pi", "al"), ("be", "Pi"), ("be", "al"))}
                            if (cl[i], cl[j]) not in dirs[z]:
                                st["PropL3_dir_fail"] += 1
                    st["PropL3_entries"] += 1
                    if pred != M[i][j]:
                        st["PropL3_entry_fail"] += 1
                        ex("PropL3", (i, j, cl[i], cl[j]))
            # Theorem L3
            for z in (x, y):
                zp = y if z == x else x
                Zz = set()
                for i in J:
                    for j in J:
                        if i != j:
                            W = fam.W(i, j)
                            if len(W) == 2 and z in W:
                                (u,) = W - {z}
                                Zz.add(u)
                Zbar = set(Q[u] for u in Zz)
                if any(fam.R[i] <= Zbar for i in J):
                    continue
                st["ThmL3_hyp"] += 1
                p2 = dict(p)
                p2[z] = [0 if K[r] in Zbar else rnd(rng) for r in range(len(K))]
                p2[zp] = [rnd(rng) for _ in range(len(K))]
                phi2, F2, g2, p2 = NK_phiF(fam, K, rng, p=p2)
                M2 = meet_literal(fam, phi2, F2)
                MJ = sub(M2, J)
                # triangular?
                arcs = {k: [l for l in range(len(J)) if l != k and MJ[k][l]] for k in range(len(J))}
                if not acyclic(list(range(len(J))), arcs):
                    st["ThmL3_not_triangular"] += 1
                if det(MJ) == 0:
                    st["ThmL3_FAIL"] += 1
                    ex("L3", (a, b, fam.m))


# ------------------------------------------------------------------ L4 (T-merge)
def merge_ok(fam, y, yp):
    for Yi in fam.Y:
        if y in Yi and yp in Yi:
            return False, "i"
    Tset = fam.Tset
    for i in range(fam.m):
        for j in range(fam.m):
            if i == j:
                continue
            W = fam.W(i, j)
            if len(W) == 2:
                if y in W:
                    (t,) = W - {y}
                    if frozenset((yp, t)) in Tset:
                        return False, "ii"
                if yp in W:
                    (t,) = W - {yp}
                    if frozenset((y, t)) in Tset:
                        return False, "ii"
            if W == {y} and yp in fam.U:
                return False, "ii"
            if W == {yp} and y in fam.U:
                return False, "ii"
    return True, ""


def rename(items, y, yp):
    f = lambda S: frozenset(y if u == yp else u for u in S)
    return [(f(A), f(B)) for A, B in items]


def t_L4():
    while time.time() - t0 < secs:
        fam, kind, e = rand_fam(es=(2, 3), mmax_range=(3, 25))
        if fam is None:
            continue
        st["fams"] += 1
        for y in fam.X:
            for yp in fam.X:
                if y >= yp:
                    continue
                ok, why = merge_ok(fam, y, yp)
                if not ok:
                    if why == "ii":
                        # control: (i) holds but (ii) fails -> how often is the merge invalid?
                        new = rename(fam.items, y, yp)
                        st["L4_ctrl_ii"] += 1
                        if len(set(new)) < fam.m or not valid(Fam(new)):
                            st["L4_ctrl_ii_invalid"] += 1
                    continue
                new = rename(fam.items, y, yp)
                st["L4_merges"] += 1
                if len(set(new)) != fam.m:
                    st["L4_dup_FAIL"] += 1
                nf = Fam(new)
                if not valid(nf) or nf.a != fam.a or nf.b != fam.b:
                    st["L4_valid_FAIL"] += 1
                    ex("L4", (sorted(map(sorted, fam.items[0])), y, yp))
                if (y in fam.U) and (yp in fam.U):
                    st["L4_Tmerge"] += 1
                # det level: entrywise equality
                if rng.random() < 0.3:
                    n = fam.n
                    phip = {u: [rnd(rng) for _ in range(n)] for u in fam.X if u != yp}
                    phi = dict(phip)
                    phi[yp] = phip[y]
                    F = [[0] * n for _ in range(n)]
                    for r in range(n):
                        for c in range(r + 1, n):
                            F[r][c] = F[c][r] = rnd(rng)
                    M1 = meet_literal(fam, phi, F)
                    M2 = meet_literal(nf, phip, F)
                    st["L4_det_tests"] += 1
                    if M1 != M2:
                        st["L4_det_FAIL"] += 1


# ------------------------------------------------------------------ L6
def t_L6():
    while time.time() - t0 < secs:
        a, b = rng.choice([(4, 4), (4, 5), (3, 5), (5, 5), (4, 6), (3, 4)])
        n = a + b - 2
        N = n + 2
        kind = rng.choice(["pm", "pmx", "random"])
        if kind == "pm" and N % 2:
            kind = "pmx"
        E = random_graph(N, rng, kind)
        P = rng.choice(E)
        x, y = sorted(P)
        X = list(range(N))
        # candidates of classes Pi, alpha, beta only
        cand = []
        for T in E:
            if T == P:
                rest = [u for u in X if u not in P]
                for S in combinations(rest, a - 2):
                    rest2 = [u for u in rest if u not in S]
                    for C in combinations(rest2, b - 2):
                        cand.append((P | frozenset(S), P | frozenset(C)))
            elif not (T & P):
                for (s0, c0) in ((x, y), (y, x)):
                    rest = [u for u in X if u not in T and u not in P]
                    for S in combinations(rest, a - 3):
                        rest2 = [u for u in rest if u not in S]
                        for C in combinations(rest2, b - 3):
                            cand.append((T | frozenset(S) | {s0}, T | frozenset(C) | {c0}))
        if len(cand) > 20000:
            cand = rng.sample(cand, 20000)
        items = gen_family(a, b, N, E, rng, seed_each_edge=False, cand=cand, mmax=rng.randrange(3, 16))
        if len(items) < 2:
            continue
        if not any((A & B) == P for A, B in items):
            continue
        fam = Fam(items)
        if not valid(fam):
            continue
        if fam.N != N:
            continue
        st["fams"] += 1
        K = sorted(set(X) - P)
        Kidx = {k: r for r, k in enumerate(K)}
        px = [rnd(rng) for _ in range(n)]
        py = [rnd(rng) for _ in range(n)]
        Qrows = nullspace([px, py], n)          # basis of annihilator (as row vectors q with q.px = 0?)
        # nullspace gives vectors q with [px;py] q = 0, i.e. q.px = q.py = 0 (dot products)
        A_ = [[0] * (n - 2) for _ in range(n - 2)]
        for r in range(n - 2):
            for c in range(r + 1, n - 2):
                A_[r][c] = A_[c][r] = rnd(rng)
        # F0 = Q^T A Q  (Q rows = Qrows): F0(u, w) = sum_{rc} Q_r(u) A_rc Q_c(w); F0 px = 0 since Q px = 0
        F0 = [[0] * n for _ in range(n)]
        for u in range(n):
            for w in range(n):
                s = 0
                for r in range(n - 2):
                    if Qrows[r][u] == 0:
                        continue
                    for c in range(n - 2):
                        if A_[r][c] and Qrows[c][w]:
                            s ^= mul(Qrows[r][u], mul(A_[r][c], Qrows[c][w]))
                F0[u][w] = s
        for u in range(n):
            assert F0[u][u] == 0
            assert _dot(F0[u], px) == 0 and _dot(F0[u], py) == 0
        F1 = [[0] * n for _ in range(n)]
        for r in range(n):
            for c in range(r + 1, n):
                F1[r][c] = F1[c][r] = rnd(rng)
        phi = {}
        for k in K:
            v = [0] * n
            v[Kidx[k]] = 1
            phi[k] = v
        phi[x], phi[y] = px, py

        def detM(e):
            F = [[F0[r][c] ^ mul(e, F1[r][c]) for c in range(n)] for r in range(n)]
            return det(meet_literal(fam, phi, F))
        pol = eps_poly(detM, fam.m, rng)
        cl = []
        for i in range(fam.m):
            A, B = fam.items[i]
            cl.append("Pi" if fam.T[i] == P else ("al" if x in A else "be"))
        npi = cl.count("Pi")

        def Lam(R):
            r_, s_ = sorted(R)
            return mul(px[Kidx[r_]], py[Kidx[s_]]) ^ mul(px[Kidx[s_]], py[Kidx[r_]])

        def J1(items2):
            m2 = len(items2)
            Mx = [[0] * m2 for _ in range(m2)]
            Ks = set(K)
            for i2 in range(m2):
                Ai = items2[i2][0]
                for j2 in range(m2):
                    Bj = items2[j2][1]
                    s = 0
                    for Qp in combinations(sorted(Ai), 2):
                        Qs = frozenset(Qp)
                        rest = Ai - Qs
                        if rest & Bj:
                            continue
                        R = Ks - (rest | Bj)
                        assert len(R) == 2
                        u, w = Qp
                        s ^= mul(F0[Kidx[u]][Kidx[w]], Lam(R))
                    Mx[i2][j2] = s
            return Mx
        al = [(fam.items[i][0] - {x}, fam.items[i][1] - {y}) for i in range(fam.m) if cl[i] == "al"]
        be = [(fam.items[i][0] - {y}, fam.items[i][1] - {x}) for i in range(fam.m) if cl[i] == "be"]
        for part in (al, be):
            if len(part) >= 1 and not valid(Fam(part)) if len(part) > 0 else False:
                st["L6_split_invalid"] += 1
        pred = 1
        fxy = _dot(px, [_dot(F1[r], py) for r in range(n)])
        for i in range(fam.m):
            if cl[i] == "Pi":
                pred = mul(pred, mul(fxy, Lam(fam.R[i])))
        for part in (al, be):
            if part:
                pred = mul(pred, det(J1(part)))
        st["L6_tests"] += 1
        lo = low_order(pol)
        if any(pol[k] for k in range(npi)):
            st["L6_lower_nonzero_FAIL"] += 1
        if pol[npi] != pred:
            st["L6_coef_FAIL"] += 1
            ex("L6", (a, b, fam.m, npi, lo))
        if pred:
            st["L6_pred_nonzero"] += 1


def _dot(u, w):
    s = 0
    for a_, b_ in zip(u, w):
        if a_ and b_:
            s ^= mul(a_, b_)
    return s


# ------------------------------------------------------------------ L7
def t_L7():
    while time.time() - t0 < secs:
        fam, kind, e = rand_fam(types=((4, 4), (4, 5), (5, 5), (3, 5), (4, 6)), es=(2,),
                                kinds=("pm", "pmx", "random", "partial", "partial"), mmax_range=(4, 40))
        if fam is None:
            continue
        for P in list(fam.Tset):
            K = sorted(set(fam.X) - P)
            if len(K) != fam.n:
                continue
            O = set(P)
            J = J_of(fam, K)
            Js = set(J)
            inJ, touch = set(), set()
            for i in range(fam.m):
                for j in range(fam.m):
                    if i == j:
                        continue
                    W = fam.W(i, j)
                    if len(W) == 2 and W <= set(K):
                        if i in Js and j in Js:
                            inJ.add(W)
                        else:
                            touch.add(W)
            L = inJ - touch
            H = [Q for Q in fam.Tset if Q <= set(K)] + sorted(L, key=sorted)
            phi, F, g, p = NK_phiF(fam, K, rng, Fsupport=H)
            M = meet_literal(fam, phi, F)
            prod = 1
            for i in range(fam.m):
                if i not in Js:
                    prod = mul(prod, mul(g[fam.T[i]], plucker_R(fam, K, p, fam.R[i])))
            lhs = det(M)
            rhs = mul(prod, det(sub(M, J)) if J else 1)
            singl = any(len(fam.W(i, j)) == 1 and fam.W(i, j) <= set(K) and (i not in Js or j not in Js)
                        for i in range(fam.m) for j in range(fam.m) if i != j)
            key = ("U=X" if fam.U == set(fam.X) else "U!=X") + (",singleton-o-labels" if singl else "")
            st["L7_tests " + key] += 1
            if lhs != rhs:
                st["L7_FAIL " + key] += 1
                if len(EX) < 8:
                    EX.append(("L7", {"items": [[sorted(A), sorted(B)] for A, B in fam.items], "P": sorted(P),
                                      "L": [sorted(w) for w in L]}))


# ------------------------------------------------------------------ L8 / L9
def shift_list(items, y, t):
    def s(S):
        return (S - {y}) | {t} if (y in S and t not in S) else S
    return [(s(A), s(B)) for A, B in items]


def t_L8():
    while time.time() - t0 < secs:
        fam, kind, e = rand_fam(types=((3, 3), (3, 4), (4, 4), (3, 5), (4, 5)), es=(1, 2, 3), mmax_range=(3, 14))
        if fam is None:
            continue
        items = list(fam.items)
        # optionally pre-shift to get non-valid lists (L9 steps)
        for _ in range(rng.randrange(0, 3)):
            y0, t0_ = rng.sample(fam.X, 2)
            items = shift_list(items, y0, t0_)
        y, t = rng.sample(fam.X, 2)
        n = fam.n
        phi = {u: [rnd(rng) for _ in range(n)] for u in fam.X}
        d = [rnd(rng) for _ in range(n)]
        F = [[0] * n for _ in range(n)]
        for r in range(n):
            for c in range(r + 1, n):
                F[r][c] = F[c][r] = rnd(rng)
        lst = Fam(items)
        lst.X = fam.X

        def detM(eps):
            ph = dict(phi)
            ph[y] = [phi[t][r] ^ mul(eps, d[r]) for r in range(n)]
            return det(meet_literal(lst, ph, F))
        pol = eps_poly(detM, 2 * len(items), rng)
        Ncnt = sum(1 for A, B in items if y in A and t in A) + sum(1 for A, B in items if y in B and t in B)
        sl = Fam(shift_list(items, y, t))
        ph2 = dict(phi)
        ph2[y] = d
        dS = det(meet_literal(sl, ph2, F))
        st["L8_tests"] += 1
        if any(pol[k] for k in range(Ncnt)):
            st["L8_low_FAIL"] += 1
        if pol[Ncnt] != dS:
            st["L8_coef_FAIL"] += 1
        if dS:
            st["L8_dS_nonzero"] += 1


def pushout(items, y, order):
    out = []
    for A, B in items:
        def s(S):
            if y not in S:
                return S
            for t in order:
                if t not in S:
                    return (S - {y}) | {t}
            raise AssertionError
        out.append((s(A), s(B)))
    return out


def t_L9():
    """single-eps flag phi(y) = sum_k eps^(k-1) phi(t_k): det M = eps^D (det M(F*) + O(eps)) on small
    families (exact interpolation of the full eps-polynomial)."""
    while time.time() - t0 < secs:
        fam, kind, e = rand_fam(types=((3, 3), (3, 4), (2, 4), (3, 5)), es=(1, 2, 3), mmax_range=(3, 9))
        if fam is None:
            continue
        y = rng.choice(fam.X)
        order = [u for u in fam.X if u != y]
        rng.shuffle(order)
        n = fam.n
        phi = {u: [rnd(rng) for _ in range(n)] for u in fam.X}
        F = [[0] * n for _ in range(n)]
        for r in range(n):
            for c in range(r + 1, n):
                F[r][c] = F[c][r] = rnd(rng)
        items = fam.items
        star = pushout(items, y, order)
        D = 0
        for A, B in items:
            for S in (A, B):
                if y in S:
                    k = next(kk for kk, t in enumerate(order) if t not in S)
                    D += k
        deg = 2 * len(items) * (len(order) - 1)
        if deg > 160:
            continue

        def detM(eps):
            ph = dict(phi)
            vec = [0] * n
            c = 1
            for t in order:
                vec = [vec[r] ^ mul(c, phi[t][r]) for r in range(n)]
                c = mul(c, eps)
            ph[y] = vec
            return det(meet_literal(fam, ph, F))
        pol = eps_poly(detM, deg, rng)
        sf = Fam(star)
        dS = det(meet_literal(sf, phi, F))
        st["L9_tests"] += 1
        if any(pol[k] for k in range(D)):
            st["L9_low_FAIL"] += 1
        if pol[D] != dS:
            st["L9_coef_FAIL"] += 1
        if dS:
            st["L9_dS_nonzero"] += 1
            if not any(pol):
                st["L9_impl_FAIL"] += 1
        vs = valid(sf) and len(set(star)) == len(star)
        st["L9_star_valid"] += vs



# ------------------------------------------------------------------ L7 with the fix
def t_L7fix():
    """L7 with L shrunk: drop pairs through a point w such that {w} labels an arc touching an o-item."""
    while time.time() - t0 < secs:
        fam, kind, e = rand_fam(types=((4, 4), (4, 5), (5, 5), (3, 5), (4, 6)), es=(2,),
                                kinds=("partial",), mmax_range=(4, 40))
        if fam is None:
            continue
        for P in list(fam.Tset):
            K = sorted(set(fam.X) - P)
            if len(K) != fam.n:
                continue
            J = J_of(fam, K); Js = set(J)
            inJ, touch, bad = set(), set(), set()
            for i in range(fam.m):
                for j in range(fam.m):
                    if i == j:
                        continue
                    W = fam.W(i, j)
                    if W <= set(K):
                        if len(W) == 2:
                            (inJ if (i in Js and j in Js) else touch).add(W)
                        if len(W) == 1 and not (i in Js and j in Js):
                            bad |= W
            L = set(Q for Q in inJ - touch if not (Q & bad))
            H = [Q for Q in fam.Tset if Q <= set(K)] + sorted(L, key=sorted)
            phi, F, g, p = NK_phiF(fam, K, rng, Fsupport=H)
            M = meet_literal(fam, phi, F)
            prod = 1
            for i in range(fam.m):
                if i not in Js:
                    prod = mul(prod, mul(g[fam.T[i]], plucker_R(fam, K, p, fam.R[i])))
            st["L7fix_tests"] += 1
            if det(M) != mul(prod, det(sub(M, J)) if J else 1):
                st["L7fix_FAIL"] += 1


# ------------------------------------------------------------------ Theorem L10
def t_L10():
    kinds = tuple(sys.argv[4].split(",")) if len(sys.argv) > 4 else ("pm", "pmx", "partial")
    while time.time() - t0 < secs:
        fam, kind, e = rand_fam(types=((4, 4), (3, 5), (4, 5), (3, 4), (5, 5)), es=(2,),
                                kinds=kinds, mmax_range=(3, 14))
        if fam is None:
            continue
        for P in list(fam.Tset):
            x, y = sorted(P)
            K = sorted(set(fam.X) - P)
            if len(K) != fam.n:
                continue
            n = fam.n
            Kidx = {k: r for r, k in enumerate(K)}
            J = J_of(fam, K); Js = set(J)
            inJ, touch = set(), set()
            for i in range(fam.m):
                for j in range(fam.m):
                    if i != j:
                        W = fam.W(i, j)
                        if len(W) == 2 and W <= set(K):
                            (inJ if (i in Js and j in Js) else touch).add(W)
            H = [Q for Q in fam.Tset if Q <= set(K)] + sorted(inJ - touch, key=sorted)
            F0 = [[0] * n for _ in range(n)]
            for Q in H:
                u, w = sorted(Q)
                c = rnd(rng)
                F0[Kidx[u]][Kidx[w]] = F0[Kidx[w]][Kidx[u]] = c
            rad = nullspace(F0, n)
            if len(rad) < 2:
                st["L10_def<2"] += 1
                continue

            def comb():
                v = [0] * n
                for bvec in rad:
                    c = rnd(rng)
                    v = [vv ^ mul(c, bb) for vv, bb in zip(v, bvec)]
                return v
            px, py = comb(), comb()
            F1 = [[0] * n for _ in range(n)]
            for r in range(n):
                for c in range(r + 1, n):
                    F1[r][c] = F1[c][r] = rnd(rng)
            phi = {}
            for k in K:
                v = [0] * n
                v[Kidx[k]] = 1
                phi[k] = v
            phi[x], phi[y] = px, py

            def Fe(e_):
                return [[F0[r][c] ^ mul(e_, F1[r][c]) for c in range(n)] for r in range(n)]
            pol = eps_poly(lambda e_: det(meet_literal(fam, phi, Fe(e_))), fam.m, rng)
            M0m = meet_literal(fam, phi, F0)
            cl = []
            for i in range(fam.m):
                A, B = fam.items[i]
                if fam.T[i] == P:
                    cl.append("Pi")
                elif x in A - B and y in B - A:
                    cl.append("al")
                elif y in A - B and x in B - A:
                    cl.append("be")
                else:
                    cl.append("o")

            def Lam(R):
                r_, s_ = sorted(R)
                return mul(px[Kidx[r_]], py[Kidx[s_]]) ^ mul(px[Kidx[s_]], py[Kidx[r_]])

            def J1(items2):
                m2 = len(items2)
                Mx = [[0] * m2 for _ in range(m2)]
                Ks = set(K)
                for i2 in range(m2):
                    Ai = items2[i2][0]
                    for j2 in range(m2):
                        Bj = items2[j2][1]
                        s = 0
                        for Qp in combinations(sorted(Ai), 2):
                            rest = Ai - frozenset(Qp)
                            if rest & Bj:
                                continue
                            R = Ks - (rest | Bj)
                            s ^= mul(F0[Kidx[Qp[0]]][Kidx[Qp[1]]], Lam(R))
                        Mx[i2][j2] = s
                return Mx
            pred = 1
            fxy = _dot(px, [_dot(F1[r], py) for r in range(n)])
            for i in range(fam.m):
                if cl[i] == "o":
                    pred = mul(pred, M0m[i][i])
                elif cl[i] == "Pi":
                    pred = mul(pred, mul(fxy, Lam(fam.R[i])))
            for part in ([(fam.items[i][0] - {x}, fam.items[i][1] - {y}) for i in range(fam.m) if cl[i] == "al"],
                         [(fam.items[i][0] - {y}, fam.items[i][1] - {x}) for i in range(fam.m) if cl[i] == "be"]):
                if part:
                    pred = mul(pred, det(J1(part)))
            npi = cl.count("Pi")
            singl = False
            for i in range(fam.m):
                for j in range(fam.m):
                    if i != j and (cl[i] == "o" or cl[j] == "o"):
                        W = fam.W(i, j)
                        if len(W) == 1 and W <= set(K):
                            singl = True
            key = ("U=X" if fam.U == set(fam.X) else "U!=X") + (",o-singletons" if singl else "")
            st["L10_tests " + key] += 1
            if pred:
                st["L10_pred_nonzero " + key] += 1
                if any(pol[k] for k in range(npi)) or pol[npi] != pred:
                    st["L10_FAIL " + key] += 1
                    if len(EX) < 4:
                        EX.append(("L10", {"items": [[sorted(A), sorted(B)] for A, B in fam.items], "P": sorted(P)}))


# ------------------------------------------------------------------ section 8.1 shift characterisation
def t_S81():
    while time.time() - t0 < secs:
        a, b = rng.choice([(3, 4), (4, 5), (5, 6), (4, 4)])
        e = rng.choice([1, 2, 3])
        N = a + b - 2 + e
        X = list(range(N))
        rng.shuffle(X)
        T = frozenset(X[:2])
        S = frozenset(X[2:a])
        C = frozenset(X[a:a + b - 2])
        A, B = T | S, T | C
        y = rng.choice(range(N))
        t = rng.choice([u for u in range(N) if u != y])
        sA = (A - {y}) | {t} if (y in A and t not in A) else A
        sB = (B - {y}) | {t} if (y in B and t not in B) else B
        pred3 = (y in S and t in C) or (y in C and t in S)
        st["S81_shift_tests"] += 1
        if (len(sA & sB) == 3) != pred3 or len(sA & sB) not in (2, 3):
            st["S81_shift_FAIL"] += 1
        order = [u for u in range(N) if u != y]
        rng.shuffle(order)
        first = lambda Sset: next(u for u in order if u not in Sset)
        As = (A - {y}) | {first(A)} if y in A else A
        Bs = (B - {y}) | {first(B)} if y in B else B
        broke = len(As & Bs) != 2
        note = (y in A and first(A) in B) or (y in B and first(B) in A)
        if y in T:
            tA, tB = first(A), first(B)
            later = tA if order.index(tA) > order.index(tB) else tB
            mine = tA != tB and ((later == tA and tA in B) or (later == tB and tB in A))
        else:
            mine = note
        tag = " yinT" if y in T else ""
        st["S81_push_tests" + tag] += 1
        if broke != note:
            st["S81_push_note_rule_wrong" + tag] += 1
        if broke != mine:
            st["S81_push_my_rule_wrong"] += 1


{"L0L1": t_L0L1, "L7fix": t_L7fix, "L10": t_L10, "S81": t_S81, "L2": t_L2, "L3": t_L3, "L4": t_L4, "L6": t_L6, "L7": t_L7, "L8": t_L8, "L9": t_L9}[test]()
st["secs"] = round(time.time() - t0)
print(json.dumps({"test": test, "seed": seed, **st}))
for tag, o in EX:
    print("EXAMPLE", tag, json.dumps(o)[:3000])
