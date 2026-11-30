r"""Second-level grading by T-classes inside the T_K-top part (proof in CALBET_C.md section 9).
For block C and n-set K: each entry of the top-part matrix N = M^(1)[C] is a polynomial whose
F-variables are classes in calT_K.  Class sets (supersets of the true supports):
  diag i : {T_i} if T_i in K; {classes containing v} if T_i & K = {v}; all calT_K if T_i & K = {}.
  arc i->j: union over Q subset A_i, |Q|=2, Q >= A_i&B_j, Q\K != {}: classes containing v if
           Q & K = {v}; all calT_K if Q subset X\K.
Give the classes real weights w; W_ij = max class weight in entry (i,j).  If the identity is the
UNIQUE max-weight assignment and every diagonal top class coefficient is nonzero, the w-top
part of det N is the product of the diagonal w-tops, so det N != 0, so Lemma N1 holds for C.
Arcs need not be acyclic.  Usage: py thmO3.py tries file.json [idx...]"""
import sys, json, itertools, random
import numpy as np
from scipy.optimize import linear_sum_assignment
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from thmO import sccs
NEG = -1e18

def class_sets(P, C, K, TK):
    L = {}
    for i in C:
        T = P[i][0] & P[i][1]
        if T <= K: L[i, i] = {T} if T in TK else set()
        elif len(T & K) == 1: v = next(iter(T & K)); L[i, i] = {c for c in TK if v in c}
        else: L[i, i] = set(TK)
        A = P[i][0]
        for j in C:
            if j == i: continue
            W = A & P[j][1]
            if len(W) > 2: continue
            s = set()
            for Q in itertools.combinations(sorted(A), 2):
                Q = set(Q)
                if not W <= Q or not (Q - K): continue
                if len(Q & K) == 1: v = next(iter(Q & K)); s |= {c for c in TK if v in c}
                else: s |= set(TK)
            if s: L[i, j] = s
    return L

def unique_id(C, L, w):
    k = len(C); W = np.full((k, k), NEG)
    for (i, j), s in L.items():
        if s: W[C.index(i), C.index(j)] = max(w[c] for c in s)
    if np.any(np.diag(W) <= NEG / 2): return False
    d = np.trace(W); r, c = linear_sum_assignment(-W)
    if W[r, c].sum() > d + 1e-9: return False
    for t in range(k):
        W2 = W.copy(); W2[t, t] = NEG; r2, c2 = linear_sum_assignment(-W2)
        if W2[r2, c2].sum() >= d - 1e-9: return False
    return True

def block_cert(P, C, n, tries, rng):
    X = sorted(set().union(*[P[i][0] | P[i][1] for i in C]))
    if len(X) <= n: return "R"
    Tall = list(set(P[i][0] & P[i][1] for i in C))
    for K in itertools.combinations(X, n):
        K = set(K); TK = [T for T in Tall if T <= K]
        if not TK: continue
        L = class_sets(P, C, K, TK)
        # first: acyclic arcs with all diagonals nonempty  (= Theorem O')
        for _ in range(tries):
            w = {c: rng.random() for c in TK}
            if unique_id(C, L, w): return "O3"
    return None

if __name__ == "__main__":
    tries = int(sys.argv[1]); d = json.load(open(sys.argv[2])); a, b = d["a"], d["b"]; n = a + b - 2
    fams = d["families"] if "families" in d else [dict(family=d["family"])]
    idxs = [int(t) for t in sys.argv[3:]] or range(len(fams)); rng = random.Random(5)
    for k in idxs:
        P = [(frozenset(A), frozenset(B)) for A, B in fams[k]["family"]]; m = len(P)
        if len(set().union(*[A | B for A, B in P])) <= n: continue
        adj = [[j for j in range(m) if j != i and len(P[i][0] & P[j][1]) <= 2] for i in range(m)]
        res = [block_cert(P, C, n, tries, rng) for C in sccs(m, adj)]
        print(json.dumps(dict(file=sys.argv[2].replace("\\", "/").split("/")[-1], idx=k, m=m, certified=all(r is not None for r in res), blocks=[(len(C), r) for C, r in zip(sccs(m, adj), res)])), flush=True)
