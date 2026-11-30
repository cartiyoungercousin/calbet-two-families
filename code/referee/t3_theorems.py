"""Referee: test hypotheses/conclusions of G4, Lemma-N evidence, Theorems U, U*, C1, O', O3, Cor. O1
on stored and freshly generated families.  Usage: py t3_theorems.py <set> <out.jsonl> [maxK]
Every random evaluation is over GF(2^16); a zero determinant is retried with fresh randomness before
being reported (Schwartz-Zippel)."""
import sys, json, glob, os, random, time
from itertools import combinations
from multiprocessing import Pool
import rgf, rfam, rmat
from rfam import pc, elems, Fam

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.normpath(os.path.join(HERE, ".."))


def load_stored():
    fams = []
    for f in sorted(glob.glob(os.path.join(DATA, "data", "*.json")) + glob.glob(os.path.join(DATA, "b", "data", "*.json"))
                    + glob.glob(os.path.join(DATA, "c", "data", "*.json"))):
        try:
            d = json.load(open(f))
        except Exception:
            continue
        tag = os.path.relpath(f, DATA).replace(os.sep, "/")
        lst = []
        if isinstance(d, dict) and "families" in d:
            for t, x in enumerate(d["families"]):
                lst.append((t, x["family"] if isinstance(x, dict) else x))
        elif isinstance(d, dict) and "family" in d:
            lst.append((0, d["family"]))
        for t, fam in lst:
            try:
                items = [(rfam.bits(A), rfam.bits(B)) for A, B in fam]
            except Exception:
                continue
            if not items:
                continue
            a, b = pc(items[0][0]), pc(items[0][1])
            fams.append((f"{tag}#{t}", a, b, items))
    return fams


def generated(seed):
    rng = random.Random(seed)
    out = []
    specs = [(3, 3, 5), (3, 3, 6), (3, 4, 6), (3, 4, 7), (4, 4, 7), (4, 4, 8), (4, 4, 9), (4, 5, 8), (4, 5, 9),
             (5, 5, 9), (5, 5, 10), (5, 6, 10)]
    for a, b, N in specs:
        for r in range(3):
            F = rfam.greedy(rng, a, b, N, tries=4000)
            out.append((f"gen_greedy_{a}_{b}_{N}_s{seed}_{r}", a, b, F.items))
        n = a + b - 2
        if N == n + 1:
            for r in range(2):
                F = rfam.perturbed_extremal(rng, a, b, N, rng.choice([6, 10, 16, 24]))
                out.append((f"gen_pert_{a}_{b}_{N}_s{seed}_{r}", a, b, F.items))
    return out


def nonzero_det(build, tries=3):
    for _ in range(tries):
        if rgf.det(build()):
            return True
    return False


def unique_identity(W, m):
    """is the identity the unique max-weight assignment for integer matrix W (None = -inf)?"""
    import numpy as np
    from scipy.optimize import linear_sum_assignment
    NEG = -10 ** 12
    A = np.array([[NEG if W[i][j] is None else W[i][j] for j in range(m)] for i in range(m)], dtype=float)
    if any(W[i][i] is None for i in range(m)):
        return False
    idv = sum(W[i][i] for i in range(m))
    r, c = linear_sum_assignment(-A)
    if A[r, c].sum() > idv:
        return False
    for i in range(m):
        B = A.copy()
        B[i, i] = NEG * 1000
        r, c = linear_sum_assignment(-B)
        v = B[r, c].sum()
        if v >= idv and v > NEG:  # another assignment ties or beats
            return False
    return True


def analyse(job):
    name, a, b, items, maxK, seed = job
    rng = random.Random(seed)
    t0 = time.time()
    fam = Fam(items)
    n, k = a + b - 2, a - 2
    m = fam.m
    N = max(elems(fam.X())) + 1
    g = rfam.f_bound(a, b)
    rec = {"name": name, "a": a, "b": b, "m": m, "N_used": pc(fam.X()), "f": g}
    rec["shape"] = rfam.shape_ok(fam, a, b)
    rec["valid"] = rfam.is_valid(fam)
    rec["bound_ok"] = m <= g
    Ts = fam.Tset()
    U = fam.U()
    rec["U"] = pc(U)
    rec["restricted"] = pc(fam.X()) == n
    if not (rec["shape"] and rec["valid"]):
        return rec
    # G4: cross terms with Q in T
    cnt = 0
    for i, (Ai, _) in enumerate(items):
        for j, (_, Bj) in enumerate(items):
            if i != j:
                X = Ai & Bj
                for P in Ts:
                    if P & ~Ai == 0 and X & ~P == 0:
                        cnt += 1
    rec["G4_T_cross_terms"] = cnt
    # meet-form M, generic
    phi = rmat.random_phi(rng, N, n)
    ctx = rmat.Ctx(fam, a, b, phi)
    Mx = ctx.M(rmat.random_F(rng, n))
    r = rgf.rank(Mx)
    if r < m:
        for _ in range(2):
            ctx = rmat.Ctx(fam, a, b, rmat.random_phi(rng, N, n))
            r = max(r, rgf.rank(ctx.M(rmat.random_F(rng, n))))
    rec["rankM"] = r
    rec["rankM_le_g"] = r <= g
    # Theorem U / U*
    Xl = elems(fam.X())
    G = [[0] * N for _ in range(N)]
    for P in Ts:
        u, v = elems(P)
        w = rgf.rnd(rng)
        G[u][v] = G[v][u] = w
    rG = rgf.rank(G)
    Ustar = all(rgf.rank([G[x] for x in elems((A | B) & U)]) == rG for A, B in items)
    rec["thmU_hyp"] = all(U & ~(A | B) == 0 for A, B in items)
    rec["thmUstar_hyp"] = Ustar
    if Ustar:
        Psi, s = rmat.symplectic_psi(G, N)
        ok = 2 * s <= n
        # check Psi^T J Psi = G
        def Jform(x, y):
            t = 0
            for l in range(s):
                t ^= rgf.mul(x[2 * l], y[2 * l + 1]) ^ rgf.mul(x[2 * l + 1], y[2 * l])
            return t
        colv = {x: [Psi[r_][x] for r_ in range(2 * s)] for x in range(N)}
        ok = ok and all(Jform(colv[u], colv[v]) == G[u][v] for u in range(N) for v in range(N))
        phiU = {x: colv[x] + [rgf.rnd(rng) for _ in range(n - 2 * s)] for x in range(N)}
        FU = {(2 * l, 2 * l + 1): 1 for l in range(s)}
        cU = rmat.Ctx(fam, a, b, phiU)
        MU = cU.M(FU)
        diag = all(MU[i][j] == 0 for i in range(m) for j in range(m) if i != j)
        nons = all(MU[i][i] for i in range(m))
        rec["thmU_construction"] = {"gram_ok": ok, "diagonal": diag, "nonsingular": nons, "s": s}
    # Theorem C1
    arcs = rmat.c1_arcs(fam)
    lam = {P: rgf.rnd(rng) for P in Ts}
    Mp = rmat.Mprime(fam, a, b, phi, lam)
    rec["C1_support_ok"] = all(Mp[i][j] == 0 for i in range(m) for j in range(m) if i != j and (i, j) not in arcs)
    rec["C1_hyp"] = rmat.acyclic(m, arcs)
    rec["rankMprime_le_g"] = rgf.rank(Mp) <= g
    if rec["C1_hyp"]:
        rec["C1_det_nonzero"] = nonzero_det(lambda: rmat.Mprime(fam, a, b, rmat.random_phi(rng, N, n),
                                                               {P: rgf.rnd(rng) for P in Ts}))
    # Theorems O', O3, Cor O1
    Ks = [rfam.bits(K) for K in combinations(Xl, n)]
    rng.shuffle(Ks)
    if pc(fam.X()) == n + 1 and U != fam.X():
        Ks = [fam.X() & ~(1 << x) for x in Xl if not (U >> x & 1)][:1] + Ks
    Ks = Ks[:maxK]
    st = {"K_tested": 0, "Op_support_viol": 0, "L_superset_viol": 0, "L_diag_exact_viol": 0,
          "Op_hyp": 0, "Op_det_zero": 0, "O3_hyp": 0, "O3_det_zero": 0, "N_K_nonsingular": 0}
    for K in Ks:
        kc = rmat.KCtx(fam, a, b, K, rng, N)
        if not kc.TK:
            continue
        st["K_tested"] += 1
        tab = [[kc.class_coeffs(i, j) for j in range(m)] for i in range(m)]
        karcs = kc.arcs()
        for i in range(m):
            for j in range(m):
                sup = set(tab[i][j])
                if i != j and sup and (i, j) not in karcs:
                    st["Op_support_viol"] += 1
                L = kc.L(i, j)
                if not sup <= L:
                    st["L_superset_viol"] += 1
                if i == j and sup != L:
                    st["L_diag_exact_viol"] += 1

        def NK():
            kc2 = rmat.KCtx(fam, a, b, K, rng, N)
            t2 = [[kc2.class_coeffs(i, j) for j in range(m)] for i in range(m)]
            lam2 = [rgf.rnd(rng) for _ in kc2.TK]
            return [[rmat.lin(t2[i][j], lam2) for j in range(m)] for i in range(m)]
        lam0 = [rgf.rnd(rng) for _ in kc.TK]
        nz = rgf.det([[rmat.lin(tab[i][j], lam0) for j in range(m)] for i in range(m)]) != 0
        if not nz:
            nz = nonzero_det(NK, tries=2)
        st["N_K_nonsingular"] += nz
        if kc.cond_a() and rmat.acyclic(m, karcs):
            st["Op_hyp"] += 1
            if not nz:
                st["Op_det_zero"] += 1
        Ls = [[kc.L(i, j) for j in range(m)] for i in range(m)]
        if all(Ls[i][i] for i in range(m)):
            for _ in range(6):
                w = [rng.randrange(0, 4) for _ in kc.TK]
                W = [[(max(w[c] for c in Ls[i][j]) if Ls[i][j] else None) for j in range(m)] for i in range(m)]
                if unique_identity(W, m):
                    st["O3_hyp"] += 1
                    if not nz:
                        st["O3_det_zero"] += 1
                    break
    rec["O"] = st
    if pc(fam.X()) == n + 1 and U != fam.X():
        x = next(x for x in Xl if not (U >> x & 1))
        kc = rmat.KCtx(fam, a, b, fam.X() & ~(1 << x), rng, N)
        rec["O1_hyp_holds"] = kc.cond_a() and rmat.acyclic(m, kc.arcs())
    rec["sec"] = round(time.time() - t0, 1)
    return rec


if __name__ == "__main__":
    which, outp = sys.argv[1], sys.argv[2]
    maxK = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    lo, hi = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, 10 ** 9)
    if which == "stored":
        fams = load_stored()
    else:
        fams = generated(int(which[3:]))
    fams = fams[lo:hi]
    jobs = [(nm, a, b, it, maxK, 1000 + t) for t, (nm, a, b, it) in enumerate(fams)]
    with Pool(4) as pool, open(outp, "a") as fo:
        for rec in pool.imap_unordered(analyse, jobs):
            fo.write(json.dumps(rec) + "\n")
            fo.flush()
