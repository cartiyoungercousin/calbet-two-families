"""For each failing orientation x (det M_0(x) == 0 generically), compute the Schur complement S on Pi
at random points and test: is some diagonal entry S_pp identically 0 (0 at 3 random points)?
Also report rank of S and whether some row / column of S is identically zero.
usage: schurdiag.py file.jsonl [pm=x^1|fam]"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd, rank, mul, inv
import itools
from itools import M0, pair
rng = random.Random(4)

def schur(M, hard, cl):
    """S = M_PiPi + M_Pi,R M_RR^{-1} M_R,Pi over GF(2^16) (char 2), R = alpha ∪ beta."""
    P = [k for k in range(len(hard)) if cl[hard[k]] == "Pi"]; R = [k for k in range(len(hard)) if cl[hard[k]] != "Pi"]
    n = len(R)
    # Gaussian elimination solve M_RR Z = M_R,Pi
    Aug = [[M[R[i]][R[j]] for j in range(n)] + [M[R[i]][P[q]] for q in range(len(P))] for i in range(n)]
    for c in range(n):
        piv = next(r for r in range(c, n) if Aug[r][c])
        Aug[c], Aug[piv] = Aug[piv], Aug[c]
        iv = inv(Aug[c][c]); Aug[c] = [mul(iv, v) for v in Aug[c]]
        for r in range(n):
            if r != c and Aug[r][c]:
                f = Aug[r][c]; Aug[r] = [v ^ mul(f, w) for v, w in zip(Aug[r], Aug[c])]
    Z = [row[n:] for row in Aug]
    S = [[M[P[i]][P[j]] for j in range(len(P))] for i in range(len(P))]
    for i in range(len(P)):
        for j in range(len(P)):
            acc = 0
            for k in range(n):
                if M[P[i]][R[k]] and Z[k][j]: acc ^= mul(M[P[i]][R[k]], Z[k][j])
            S[i][j] ^= acc
    return S, [hard[k] for k in P]

if __name__ == "__main__":
    for line in open(sys.argv[1]):
        d = json.loads(line); fam = Fam(d["family"])
        pmap = {}
        for t in fam.Tset:
            u, w = sorted(t); pmap[u] = w; pmap[w] = u
        itools.partner = lambda f_, u: pmap[u]
        for x in fam.X:
            K = [w for w in fam.X if w not in (x, pmap[x])]
            draws = []
            for _ in range(3):
                M, hard, cl = M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, pmap[w]): rnd(rng) for w in K})
                draws.append((M, hard, cl))
            if any(det(M) for M, _, _ in draws): continue
            Ss = [schur(M, hard, cl) for M, hard, cl in draws]
            p_ = len(Ss[0][0])
            zd = [i for i in range(p_) if all(S[i][i] == 0 for S, _ in Ss)]
            zr = [i for i in range(p_) if all(not any(S[i]) for S, _ in Ss)]
            zc = [i for i in range(p_) if all(not any(S[k][i] for k in range(p_)) for S, _ in Ss)]
            print(d.get("name"), "x", x, "t_P", p_, "rank S", rank(Ss[0][0]), "zero diag", len(zd), "zero rows", len(zr), "zero cols", len(zc), flush=True)
