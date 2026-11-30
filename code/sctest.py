"""Second candidate (S,C form): M'_ij = omega ^ phi(S_i) ^ phi(C_j), phi generic, omega either
'T'  : sum_{P in T} lam_P phi(P)    or   'gen': a generic 2-form.  rank M' <= g by Lemma R."""
import sys, json, random
from itertools import combinations
from gf import mul, rnd, rank, det

def Mprime(fam, a, b, mode, seed):
    random.seed(seed); n = a + b - 2
    P = [(frozenset(A), frozenset(B)) for A, B in fam]
    X = sorted(set().union(*[A | B for A, B in P]))
    phi = {x: [rnd() for _ in range(n)] for x in X}
    S = [sorted(A - B) for A, B in P]; C = [sorted(B - A) for A, B in P]
    if mode == 'T':
        terms = [(rnd(), [phi[x] for x in sorted(Tk)]) for Tk in {A & B for A, B in P}]
    else:  # generic 2-form = sum over coordinate planes with random coefficients
        E = [[1 if r == c else 0 for r in range(n)] for c in range(n)]
        terms = [(rnd(), [E[r], E[s]]) for r, s in combinations(range(n), 2)]
    m = len(P); M = [[0] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            if set(S[i]) & set(C[j]): continue
            tot = 0
            for lam, vs in terms:
                cols = [phi[x] for x in S[i]] + vs + [phi[x] for x in C[j]]
                d = det([list(r) for r in zip(*cols)])
                if d: tot ^= mul(lam, d)
            M[i][j] = tot
    return M

if __name__ == "__main__":
    d = json.load(open(sys.argv[1])); a, b = d["a"], d["b"]; mode = sys.argv[2]
    fams = d["families"] if "families" in d else [dict(family=d["family"])]
    for t, ent in enumerate(fams):
        fam = ent["family"]; M = Mprime(fam, a, b, mode, t); rk = rank(M)
        used = len(set().union(*[set(A) | set(B) for A, B in fam]))
        print(json.dumps(dict(file=sys.argv[1].split("/")[-1], mode=mode, idx=t, m=len(fam), used=used, rankM=rk, full=rk == len(fam))), flush=True)
