"""Proven class cuts for the PM model (agent K). Each cut: (list of item indices, bound, reason).
Class (ZS, ZC[, r][, T]): items with ZS ⊆ S_i, ZC ⊆ C_i (and r_i = r, T_i = T).
Reduction: (A - ZS, B - ZC) is a valid (a-|ZS|, b-|ZC|) family (ZS ∩ B_j = ∅ and ZC ∩ A_j = ∅ for j in class,
so all cross intersections are unchanged; T unchanged).  Bounds used (all proved):
  * min(a',b') <= 4 : f(a',b')  [Theorem 4 / Bollobas a'<=3 / f(2,.)=1, symmetric in (a,b)]
  * r fixed        : f(a',b')  [Theorem R: reduced sets lie in X - ZS - ZC - r, of size a'+b'-2]
  * T fixed        : C(|S'|+|C'|, |S'|) [Bollobas for (S_i - ZS, C_i - ZC)]
"""
from itertools import combinations
from math import comb
from pmlib import f_ab


def class_cuts(a, b, its, maxz=2, use_r=True, use_T=True):
    N = a + b - 1
    S = [A - B for A, B, t, r in its]
    C = [B - A for A, B, t, r in its]
    cuts = []
    pts = range(N)
    for zs in range(0, maxz + 1):
        for zc in range(0, maxz + 1):
            if zs + zc == 0:
                continue
            ap, bp = a - zs, b - zc
            if ap < 2 or bp < 2:
                continue
            gen = min(ap, bp) <= 4
            for ZS in combinations(pts, zs):
                ZSs = frozenset(ZS)
                for ZC in combinations([p for p in pts if p not in ZSs], zc):
                    ZCs = frozenset(ZC)
                    cl = [i for i in range(len(its)) if ZSs <= S[i] and ZCs <= C[i]]
                    if gen:
                        bd = f_ab(ap, bp)
                        if len(cl) > bd:
                            cuts.append((cl, bd, f"gen{zs}{zc}"))
                    if use_r:
                        bd = f_ab(ap, bp)
                        for r in pts:
                            cr = [i for i in cl if its[i][3] == r]
                            if len(cr) > bd and not gen:
                                cuts.append((cr, bd, f"R{zs}{zc}"))
                    if use_T:
                        bd = comb(a + b - 4 - zs - zc, a - 2 - zs)
                        for t in range(N // 2):
                            ct = [i for i in cl if its[i][2] == t]
                            if len(ct) > bd:
                                cuts.append((ct, bd, f"T{zs}{zc}"))
    # zero-Z versions
    for r in pts:
        cr = [i for i in range(len(its)) if its[i][3] == r]
        if len(cr) > f_ab(a, b):
            cuts.append((cr, f_ab(a, b), "R00"))
    for t in range(N // 2):
        ct = [i for i in range(len(its)) if its[i][2] == t]
        cuts.append((ct, comb(a + b - 4, a - 2), "T00"))
    return cuts


def thmU_cuts(a, b, its, maxz=1):
    """Theorem U (CALBET.md): a valid family with every T-point inside every A_i∪B_i has <= f.
    For TT ⊆ PM: items with T_i ∈ TT and r_i ∉ ∪TT (and ZS ⊆ S_i, ZC ⊆ C_i with Z ∩ ∪TT = ∅) form,
    after deleting Z, a valid (a-|ZS|, b-|ZC|) family satisfying Theorem U's hypothesis."""
    N = a + b - 1
    S = [A - B for A, B, t, r in its]
    C = [B - A for A, B, t, r in its]
    cuts = []
    for k in range(1, N // 2 + 1):
        for TT in combinations(range(N // 2), k):
            UT = {2 * t for t in TT} | {2 * t + 1 for t in TT}
            base = [i for i in range(len(its)) if its[i][2] in TT and its[i][3] not in UT]
            free = [p for p in range(N) if p not in UT]
            for zs in range(0, maxz + 1):
                for zc in range(0, maxz + 1):
                    ap, bp = a - zs, b - zc
                    bd = f_ab(ap, bp)
                    for ZS in combinations(free, zs):
                        for ZC in combinations([p for p in free if p not in ZS], zc):
                            cl = [i for i in base if set(ZS) <= S[i] and set(ZC) <= C[i]]
                            if len(cl) > bd:
                                cuts.append((cl, bd, f"U{k}_{zs}{zc}"))
    return cuts
