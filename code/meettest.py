r"""Method test (Grassmann-Cayley form of Theorem R).
For phi: K^X -> K^n (n=a+b-2), char K = 2, and an alternating form F on K^n:
   M_ij = F(phi(A_i) v phi(B_j))   (meet in Lambda^2)
        = sum_{A' subset A_i, |A'|=a-2} det[phi(A') | phi(B_j)] * F(phi(u), phi(v)),  {u,v} = A_i \ A'.
Lemma R  =>  rank M <= g(n, a-2) for EVERY phi, F.  So if M is nonsingular for generic phi, F,
then |I| <= g.  This script computes rank M (random phi, F over GF(2^16)) for given families."""
import sys, json, random
from itertools import combinations
from gf import mul, rnd, rank, det

def meet_matrix(fam, a, b, seed=0):
    random.seed(seed)
    n = a + b - 2
    X = sorted(set().union(*[set(A) | set(B) for A, B in fam]))
    phi = {x: [rnd() for _ in range(n)] for x in X}
    Fm = [[0] * n for _ in range(n)]
    for r in range(n):
        for c in range(r + 1, n):
            Fm[r][c] = Fm[c][r] = rnd()
    def F(u, v):
        tot = 0
        for r in range(n):
            if u[r]:
                s = 0
                for c in range(n):
                    if v[c] and Fm[r][c]: s ^= mul(Fm[r][c], v[c])
                tot ^= mul(u[r], s)
        return tot
    m = len(fam); M = [[0] * m for _ in range(m)]
    for i, (A, _) in enumerate(fam):
        A = sorted(A)
        for j, (_, B) in enumerate(fam):
            B = sorted(B)
            if len(set(A) & set(B)) >= 3: continue
            tot = 0
            for Ap in combinations(A, a - 2):
                if set(Ap) & set(B): continue
                cols = [phi[x] for x in Ap] + [phi[x] for x in B]
                d = det([list(r) for r in zip(*cols)])
                if d:
                    u, v = [x for x in A if x not in Ap]
                    tot ^= mul(d, F(phi[u], phi[v]))
            M[i][j] = tot
    return M

if __name__ == "__main__":
    fn = sys.argv[1]; d = json.load(open(fn))
    a, b = d["a"], d["b"]
    fams = d["families"] if "families" in d else [dict(family=d["family"])]
    for t, ent in enumerate(fams):
        fam = ent["family"]
        M = meet_matrix(fam, a, b, seed=t)
        rk = rank(M)
        used = len(set().union(*[set(A) | set(B) for A, B in fam]))
        print(json.dumps(dict(file=fn.split("/")[-1], idx=t, m=len(fam), used=used, rankM=rk, full=rk == len(fam))), flush=True)
