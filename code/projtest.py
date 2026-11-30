"""Test of the projection method on random valid GENERAL families.
M_ij = omega ^ phi(S_i) ^ phi(C_j) in Lambda^n(K^n), K = GF(2^16), phi generic, omega = sum_{P in T} lam_P phi(P).
If M is nonsingular, Lemma R gives |I| <= g. We record rank(M) vs |I|."""
import random, sys, json
from itertools import combinations
from gf import mul, rnd, rank, det
from check import check, f

def random_family(a, b, N, tries, rng):
    fam = []  # (S, T, C) frozensets
    def ok_pair(p, q, Ts):
        A = p[0] | p[1]; B = q[1] | q[2]
        W = A & B
        return not any(W <= T for T in Ts)
    for _ in range(tries):
        X = list(range(N)); rng.shuffle(X)
        T = frozenset(X[:2]); S = frozenset(X[2:a]); C = frozenset(X[a:a + b - 2])
        new = (S, T, C); Ts = [p[1] for p in fam] + [T]
        good = all(ok_pair(new, p, Ts) and ok_pair(p, new, Ts) for p in fam)
        if good:
            # also old pairs vs new T
            for p in fam:
                for q in fam:
                    if p is not q and ((p[0] | p[1]) & (q[1] | q[2])) <= T: good = False; break
                if not good: break
        if good: fam.append(new)
    return fam

def Mmatrix(fam, N, n, weights='generic'):
    phi = [[rnd() for _ in range(n)] for _ in range(N)]  # phi[x] in K^n
    Ts = sorted({p[1] for p in fam}, key=sorted)
    lam = {P: rnd() for P in Ts}
    m = len(fam); M = [[0] * m for _ in range(m)]
    for i, (Si, Ti, Ci) in enumerate(fam):
        for j, (Sj, Tj, Cj) in enumerate(fam):
            if Si & Cj: continue
            tot = 0
            for P in Ts:
                if P & Si or P & Cj: continue
                cols = [phi[x] for x in sorted(Si)] + [phi[x] for x in sorted(P)] + [phi[x] for x in sorted(Cj)]
                d = det([list(r) for r in zip(*cols)])
                tot ^= mul(lam[P], d) if weights == 'generic' else d
            M[i][j] = tot
    return M

if __name__ == "__main__":
    a, b, N, reps = map(int, sys.argv[1:5]); seed = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    rng = random.Random(seed); random.seed(seed + 1)
    n = a + b - 2
    for r in range(reps):
        fam = random_family(a, b, N, 4000, rng)
        ok = check([(p[0] | p[1], p[1] | p[2]) for p in fam], a, b)[0]
        M = Mmatrix(fam, N, n)
        rk = rank(M)
        used = len(set().union(*[p[0] | p[1] | p[2] for p in fam]))
        print(json.dumps(dict(a=a, b=b, N=N, m=len(fam), valid=ok, rankM=rk, full=(rk == len(fam)), f=f(a, b), used=used)), flush=True)
