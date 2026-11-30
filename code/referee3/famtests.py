"""Per-family battery used by the exhaustive and random runs.
test_family(items, rng, literal) -> dict of flags/counters (all failures are flagged with 'FAIL_*')."""
import numpy as np
from r3lib import *
from qs import *


def p6_check(fam):
    """Theorem P6: for every T-pair P = {p,q} in split position, check the three classes.
    returns (n_split_pairs, failures)"""
    a, b, n = fam.a, fam.b, fam.n
    nsplit = 0; fails = []
    for P in fam.Tset:
        p, q = el(P)
        IP, Ipq, Iqp = [], [], []
        okP = True
        for i, (A, B) in enumerate(fam.items):
            S = A & ~B; Cc = B & ~A
            if fam.T[i] == P:
                IP.append(i)
            elif (S >> p) & 1 and (Cc >> q) & 1:
                Ipq.append(i)
            elif (S >> q) & 1 and (Cc >> p) & 1:
                Iqp.append(i)
            else:
                okP = False; break
        if not okP:
            continue
        nsplit += 1
        # class I_P: Bollobas system (S_i, C_i) of type (a-2, b-2)
        for i in IP:
            Ai, Bi = fam.items[i]
            if (Ai & ~Bi) & (Bi & ~Ai):
                fails.append("P_diag")
            for j in IP:
                if i != j:
                    Aj, Bj = fam.items[j]
                    if not ((Ai & ~Bi) & (Bj & ~Aj)):
                        fails.append("P_bollobas")
                    if (Ai & Bj) != (P | ((Ai & ~Bi) & (Bj & ~Aj))):
                        fails.append("P_formula")
        if len(IP) > C(n - 2, a - 2):
            fails.append("P_size")
        for cls, (dp, dq) in ((Ipq, (p, q)), (Iqp, (q, p))):
            if not cls:
                continue
            new = [(fam.items[i][0] & ~(1 << dp), fam.items[i][1] & ~(1 << dq)) for i in cls]
            if any(pc(A) != a - 1 or pc(B) != b - 1 for A, B in new):
                fails.append("class_type")
            if any((A & B) != fam.T[i] for (A, B), i in zip(new, cls)):
                fails.append("class_T")
            for s, i in enumerate(cls):
                for t, j in enumerate(cls):
                    if s != t and (new[s][0] & new[t][1]) != (fam.items[i][0] & fam.items[j][1]):
                        fails.append("class_intersection_changed")
            if not valid_literal(new):
                fails.append("class_invalid")
            if len(cls) > f_ab(a - 1, b - 1) and a - 1 >= 2:
                fails.append("class_exceeds_f(a-1,b-1)")   # would be a counterexample one level down
        if fam.m > C(n - 2, a - 2) + 2 * f_ab(a - 1, b - 1):
            fails.append("P6_bound")
    return nsplit, fails


def general_E_search(fam, cap=20000):
    """Theorem C search in general form: grow E (non-T pairs) keeping E-labelled arcs acyclic; (i) is
    monotone in E, so only maximal sets matter.  Randomised restarts plus DFS over label orderings."""
    import random
    rng = random.Random(7)
    fr = free_pairs(fam)
    labs = list(fam.lab.keys())
    for _ in range(cap):
        rng.shuffle(labs)
        E = list(fr); arcs = []
        for W in labs:
            na = arcs + fam.lab[W]
            if acyclic(fam.m, na) is not None:
                arcs = na; E.append(W)
        ok_i, order = thmC_hyp(fam, E)
        if ok_i:
            return E
    return None


def test_family(items, rng, literal=False, do_lemmaN=True, mu_cap=200000):
    out = {}
    fam = Fam(items)
    n1, fl = p6_check(fam)
    out["p6_split"] = n1
    for f_ in fl:
        out["FAIL_p6_" + f_] = out.get("FAIL_p6_" + f_, 0) + 1
    if not fam.np1UX:
        return out
    out["np1UX"] = 1
    if do_lemmaN:
        okd = False
        for _ in range(3):
            phi, F = generic_phiF(fam.N, fam.n, rng)
            ns = nullspace(phi)
            v = ns[0]; G = matmul(matmul(phi.T.copy(), F), phi)
            if det(formula_M(fam, G, v)):
                okd = True; break
        if not okd:
            out["FAIL_lemmaN_generic_zero"] = 1
    if not fam.is_pm():
        out["nonpm"] = 1
        nc = noncut_big(fam)
        if any(not qsharp_holds(fam, x) for x in nc):
            out["FAIL_noncut"] = 1
        x = rng.choice(nc)
        G, v, (Nx, Ix, Z) = special_point(fam, x, rng)
        if literal:
            phi, F = phiF_from_Gv(G, v, rng); M = meet_literal(fam, phi, F)
            Mf = formula_M(fam, G, v)
            c = next((smul(int(M[i, i]), inv(int(Mf[i, i]))) for i in range(fam.m) if Mf[i, i]), 1)
            if np.any(M != mul(Mf, c)):
                out["FAIL_literal"] = 1
        else:
            M = formula_M(fam, G, v)
        blk = M[np.ix_(Ix, Ix)]
        if np.any(blk[~np.eye(len(Ix), dtype=bool)]) or not np.all(np.diag(blk)):
            out["FAIL_qsharp_special"] = 1
        okg = False
        for _ in range(4):
            G2, v2 = generic_point(fam, x, rng)
            if det(formula_M(fam, G2, v2)):
                okg = True; break
        if not okg:
            out["FAIL_qsharp_generic"] = 1
        return out
    out["pm"] = 1
    adj = fam.tadj(); partner = {u: next(iter(adj[u])) for u in adj}
    fr = free_pairs(fam)
    if fr:
        out["free"] = 1
        u, w = el(fr[0]); x = partner[u]
        sp = special_point(fam, x, rng, plus=True)
        if sp is None:
            out["FAIL_qplus_none"] = 1
        else:
            G, v, (Nx, Ix, Z) = sp
            M = formula_M(fam, G, v)
            blk = M[np.ix_(Ix, Ix)]
            if np.any(blk[~np.eye(len(Ix), dtype=bool)]) or not np.all(np.diag(blk)):
                out["FAIL_qplus_special"] = 1
        return out
    out["saturated"] = 1
    mu = good_disjoint_mu(fam, cap=mu_cap)
    E = mu
    if mu is None:
        out["sat_no_disjoint_mu"] = 1
        E = general_E_search(fam, cap=300)
        if E is None:
            out["SAT_NO_E_FOUND"] = 1
            return out
    ok_i, order = thmC_hyp(fam, E)
    assert ok_i and order is not None
    for _ in range(4):
        G, v, h = thmC_point(fam, E, rng)
        M = formula_M(fam, G, v)
        pos = {i: t for t, i in enumerate(order)}
        tri = all(M[i, j] == 0 for (i, j) in fam.arcs if pos[j] < pos[i])
        if tri and all(M[i, i] for i in range(fam.m)) and det(M):
            out["C_ok"] = 1
            break
    else:
        out["FAIL_C"] = 1
    return out
