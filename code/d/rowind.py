"""Flexible-test-vector test.  For each family and n-set K, compute the rank of the m vectors
iota_{Lambda_K} phi(A_i) in Lambda^{a-2}(K)  [V_A]  and of iota_{Lambda_K} phi(B_j) in Lambda^{b-2}(K)  [V_B].
Full rank in V_A (or V_B) already implies |I| <= f (test vectors can be chosen freely), and is implied
by det N_K != 0.  Output: logs/rowind.jsonl."""
import sys, json, random
from itertools import combinations
from multiprocessing import Pool
from common import *


def iota_rows(nk, sets, deg):
    """rows: for each set Z (bitmask), coefficients of iota_Lambda phi(Z) on e(S'), S' in C(K,deg)."""
    cols = list(combinations(nk.Kl, deg))
    colidx = {bits(c): t for t, c in enumerate(cols)}
    rows = []
    for Z in sets:
        row = [0] * len(cols)
        for Q in combinations(elems(Z), 2):
            l = nk.Lam(*Q)
            if not l:
                continue
            R = Z & ~bits(Q)
            RK = R & nk.K
            RO = elems(R & ~nk.K)
            # phi(R) = e(RK) ^ psi(RO): coefficient on e(S') is det psi[S' \ RK, RO] if S' contains RK
            free = [p for p in nk.Kl if not (RK >> p) & 1]
            for extra in combinations(free, len(RO)):
                d = detsub(nk.psi, list(extra), RO)
                if d:
                    row[colidx[RK | bits(extra)]] ^= mul(l, d)
        rows.append(row)
    return rows


def job(arg):
    name, a, b, items = arg
    n = a + b - 2
    fam = Fam(items); X = fam.X(); U = fam.U()
    res = []
    for Kt in combinations(elems(X), n):
        K = bits(Kt)
        best = [0, 0, 0]
        for s in range(2):
            nk = NK(items, K, random.Random(hash((name, K, s)) & 0xffffffff))
            rA = rgf.rank(iota_rows(nk, [A for A, B in items], a - 2))
            rB = rgf.rank(iota_rows(nk, [B for A, B in items], b - 2))
            dN = rgf.rank(nk.matrix())
            best = [max(best[0], rA), max(best[1], rB), max(best[2], dN)]
            if min(best) == len(items):
                break
        res.append(dict(out=elems(X & ~K), Uout=pc(U & ~K), rA=best[0], rB=best[1], rN=best[2]))
    return dict(name=name, a=a, b=b, m=len(items), U=pc(U), X=pc(X), Ks=res)


if __name__ == "__main__":
    fams = [f for f in load_all() if pc(Fam(f[3]).X()) > f[1] + f[2] - 2]
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9
    fams = [f for f in fams if len(f[3]) <= lim]
    with Pool(10) as P, open(sys.argv[1], "w") as fo:
        for rec in P.imap_unordered(job, fams):
            fo.write(json.dumps(rec) + "\n"); fo.flush()
