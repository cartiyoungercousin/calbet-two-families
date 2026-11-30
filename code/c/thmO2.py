r"""Lexicographic refinement of Theorem O' (proof sketch in CALBET_C.md section 9).
For a block C (strongly connected for the generic M-support), an n-set K and a subset
Tsub of calT_K, the Tsub-graded top part of det M (phi|_K = I) is the product of the diagonal
top parts iff the REFINED arc digraph is acyclic:
   diag ok(i): T_i in Tsub, or T_i & K = {v} with v in U(Tsub), or T_i & K = {} and Tsub != {};
   arc i->j (i != j): exists Q subset A_i, |Q| = 2, Q >= A_i & B_j, Q \ K nonempty and
                      (|Q \ K| = 2 and Tsub != {}) or (Q & K = {v}, v in U(Tsub)).
If all diagonals are ok and arcs have cycles, the top part is det of a block-triangular matrix:
recurse on each strongly connected component of the arcs with a smaller Tsub (any nonempty
subset), which is a further (lexicographic) grading of the same polynomial.
Usage: py thmO2.py file.json [idx ...]"""
import sys, json, itertools
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from thmO import sccs

def U_of(Ts): return set().union(*Ts) if Ts else set()

def diag_ok(T, K, Ts, UT):
    return (T <= K and T in Ts) or (len(T & K) == 1 and (T & K) <= UT) or (not (T & K) and bool(Ts))

def arcs(P, C, K, Ts, UT):
    E = []
    for i in C:
        A = P[i][0]
        for j in C:
            if i == j: continue
            W = A & P[j][1]
            if len(W) > 2: continue
            for Q in itertools.combinations(sorted(A), 2):
                Q = set(Q)
                if not W <= Q or not (Q - K): continue
                if (len(Q - K) == 2 and Ts) or (len(Q & K) == 1 and (Q & K) <= UT):
                    E.append((i, j)); break
    return E

def cert(P, C, K, Ts, depth=0, budget=[0]):
    budget[0] += 1
    if budget[0] > 20000: return False
    UT = U_of(Ts)
    if not all(diag_ok(P[i][0] & P[i][1], K, Ts, UT) for i in C): return False
    E = arcs(P, C, K, Ts, UT)
    pos = {v: t for t, v in enumerate(C)}
    adj = [[pos[j] for (i, j) in E if i == v] for v in C]
    comps = [[C[t] for t in comp] for comp in sccs(len(C), adj)]
    big = [c for c in comps if len(c) > 1]
    if not big: return True
    for c in big:
        Tc = [T for T in Ts]
        ok = False
        # try every proper nonempty subset of Ts (small) -- refinement
        for r in range(len(Tc) - 1, 0, -1):
            for sub in itertools.combinations(Tc, r):
                if cert(P, c, K, list(sub), depth + 1, budget): ok = True; break
            if ok: break
        if not ok: return False
    return True

def family_ok(P, n):
    m = len(P)
    adj = [[j for j in range(m) if j != i and len(P[i][0] & P[j][1]) <= 2] for i in range(m)]
    for C in sccs(m, adj):
        X = sorted(set().union(*[P[i][0] | P[i][1] for i in C]))
        if len(X) <= n: continue
        Tall = list(set(P[i][0] & P[i][1] for i in C))
        good = False
        for K in itertools.combinations(X, n):
            K = set(K); TK = [T for T in Tall if T <= K]
            if cert(P, C, K, TK, budget=[0]): good = True; break
        if not good: return False, len(C)
    return True, None

if __name__ == "__main__":
    d = json.load(open(sys.argv[1])); a, b = d["a"], d["b"]; n = a + b - 2
    fams = d["families"] if "families" in d else [dict(family=d["family"])]
    idxs = [int(t) for t in sys.argv[2:]] or range(len(fams))
    for k in idxs:
        P = [(frozenset(A), frozenset(B)) for A, B in fams[k]["family"]]
        ok, bad = family_ok(P, n)
        print(json.dumps(dict(file=sys.argv[1].replace("\\", "/").split("/")[-1], idx=k, m=len(P), certified=ok, bad_block=bad)), flush=True)
