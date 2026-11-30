r"""Test of the projected (subspace) version of Theorem R on a general-ground-set family.

Points x get random vectors v_x in K^n, K = GF(2^16), n = a+b-2.  For a family (S_i,T_i,C_i)
form q = sum_{P in 𝒯} lam_P v_P in Λ^2 (random lam_P) and the m x m matrix
    M_ij = < q ∧ v_{S_j} , v_{C_i} >   (coefficient in Λ^n = K).
rank M <= rank(q∧ : Λ^{a-2} -> Λ^a) <= g(n, a-2) = f(a,b) by Lemma R (char 2, any ω).
So 'M nonsingular for every valid family' would prove the conjecture.  This script reports
rank M (generic: max over a few random trials) versus m.
Usage: projrank.py family.json [trials]   (json: {"a","b","family":[[A,B],...]})"""
import sys, json, random, itertools

# GF(2^16) with primitive polynomial x^16+x^12+x^3+x+1 (0x1100B)
POLY, Q = 0x1100B, 1 << 16
EXP = [0] * (2 * Q); LOG = [0] * Q
x = 1
for i in range(Q - 1):
    EXP[i] = x; LOG[x] = i
    x <<= 1
    if x & Q: x ^= POLY
for i in range(Q - 1, 2 * Q): EXP[i] = EXP[i - (Q - 1)]
def mul(a, b): return 0 if a == 0 or b == 0 else EXP[LOG[a] + LOG[b]]
def inv(a): return EXP[(Q - 1) - LOG[a]]

def det(rows):
    M = [r[:] for r in rows]; k = len(M); d = 1
    for c in range(k):
        p = next((r for r in range(c, k) if M[r][c]), None)
        if p is None: return 0
        M[c], M[p] = M[p], M[c]; d = mul(d, M[c][c]); iv = inv(M[c][c])
        for r in range(c + 1, k):
            if M[r][c]:
                f = mul(M[r][c], iv)
                M[r] = [u ^ mul(f, w) for u, w in zip(M[r], M[c])]
    return d

def rank(Mat):
    M = [r[:] for r in Mat]; rk = 0; cols = len(M[0]) if M else 0
    for c in range(cols):
        p = next((r for r in range(rk, len(M)) if M[r][c]), None)
        if p is None: continue
        M[rk], M[p] = M[p], M[rk]; iv = inv(M[rk][c])
        for r in range(len(M)):
            if r != rk and M[r][c]:
                f = mul(M[r][c], iv)
                M[r] = [u ^ mul(f, w) for u, w in zip(M[r], M[rk])]
        rk += 1
    return rk

def wedge(vecs, n):
    """coords of v_1∧...∧v_k: dict K(tuple) -> k x k minor."""
    k = len(vecs)
    return {K: det([[v[c] for c in K] for v in vecs]) for K in itertools.combinations(range(n), k)}

def proj_matrix(fam, a, b, rng, lam=True, V=None):
    n = a + b - 2
    pts = sorted(set().union(*[set(A) | set(B) for A, B in fam]))
    if V is None: V = {p: [rng.randrange(Q) for _ in range(n)] for p in pts}
    trip = []
    for A, B in fam:
        A, B = set(A), set(B); T = A & B
        trip.append((sorted(A - T), tuple(sorted(T)), sorted(B - T)))
    Ts = sorted(set(t for _, t, _ in trip))
    q = {}
    for P in Ts:
        l = rng.randrange(1, Q) if lam else 1
        for K, val in wedge([V[p] for p in P], n).items():
            q[K] = q.get(K, 0) ^ mul(l, val)
    qS = []
    for S, _, _ in trip:
        w = wedge([V[p] for p in S], n); out = {}
        for K in itertools.combinations(range(n), a):
            s = 0
            for I in itertools.combinations(K, 2):
                J = tuple(c for c in K if c not in I)
                if q.get(I) and w.get(J): s ^= mul(q[I], w[J])
            out[K] = s
        qS.append(out)
    vC = [wedge([V[p] for p in C], n) for _, _, C in trip]
    full = tuple(range(n))
    M = []
    for i in range(len(fam)):
        row = []
        for j in range(len(fam)):
            s = 0
            for K, val in qS[j].items():
                if val:
                    Kc = tuple(c for c in full if c not in K)
                    if vC[i].get(Kc): s ^= mul(val, vC[i][Kc])
            row.append(s)
        M.append(row)
    return M

def proj_rank(fam, a, b, trials=2, seed=1):
    rng = random.Random(seed)
    return max(rank(proj_matrix(fam, a, b, rng)) for _ in range(trials))

if __name__ == "__main__":
    d = json.load(open(sys.argv[1])); tr = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    fam = d['family']
    print(sys.argv[1].replace('\\', '/').split('/')[-1], 'm =', len(fam), 'proj rank =', proj_rank(fam, d['a'], d['b'], tr))
