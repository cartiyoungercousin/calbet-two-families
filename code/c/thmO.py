r"""Coverage of Theorem O (with the SCC reduction) on stored families.
Theorem O: if some n-set K contains U and the digraph  i -> j  (i != j, |A_i & B_j| <= 2,
(A_i & B_j) \ K nonempty)  is acyclic, then det M != 0 (meet form), hence |I| <= f.
SCC: det M = prod over strong components C of the support digraph (i->j iff |A_i&B_j| <= 2);
each block is the M of a valid sub-family, and is certified if it is restricted (|X_C| <= n),
satisfies Theorem U (U_C subset of every Y_i), or Theorem O (with its own U_C, some n-set K)."""
import sys, json, itertools
from collections import Counter

def sccs(m, adj):
    idx = {}; low = {}; st = []; on = set(); out = []; c = [0]
    sys.setrecursionlimit(10000)
    def dfs(v):
        idx[v] = low[v] = c[0]; c[0] += 1; st.append(v); on.add(v)
        for w in adj[v]:
            if w not in idx: dfs(w); low[v] = min(low[v], low[w])
            elif w in on: low[v] = min(low[v], idx[w])
        if low[v] == idx[v]:
            comp = []
            while True:
                w = st.pop(); on.discard(w); comp.append(w)
                if w == v: break
            out.append(comp)
    for v in range(m):
        if v not in idx: dfs(v)
    return out

def acyclic(nodes, E):
    nodes = list(nodes); indeg = {v: 0 for v in nodes}; adj = {v: [] for v in nodes}
    for i, j in E: adj[i].append(j); indeg[j] += 1
    st = [v for v in nodes if indeg[v] == 0]; seen = 0
    while st:
        v = st.pop(); seen += 1
        for w in adj[v]:
            indeg[w] -= 1
            if indeg[w] == 0: st.append(w)
    return seen == len(nodes)

def block_ok(P, C, n):
    X = set().union(*[P[i][0] | P[i][1] for i in C]); U = set().union(*[P[i][0] & P[i][1] for i in C])
    if len(X) <= n: return "R"
    if all(U <= (P[i][0] | P[i][1]) for i in C): return "U"
    if len(U) > n: return None
    rest = sorted(X - U)
    for add in itertools.combinations(rest, n - len(U)):
        K = U | set(add)
        E = [(i, j) for i in C for j in C if i != j and len(P[i][0] & P[j][1]) <= 2 and (P[i][0] & P[j][1]) - K]
        if acyclic(C, E): return "O"
    return None

if __name__ == "__main__":
    a_tot = Counter(); n_fam = 0
    for fn in sys.argv[1:]:
        d = json.load(open(fn)); a, b = d["a"], d["b"]; n = a + b - 2
        for k, ent in enumerate(d["families"] if "families" in d else [dict(family=d["family"])]):
            P = [(frozenset(A), frozenset(B)) for A, B in ent["family"]]; m = len(P)
            X = set().union(*[A | B for A, B in P])
            if len(X) <= n: continue
            n_fam += 1
            whole = block_ok(P, list(range(m)), n)
            adj = [[j for j in range(m) if j != i and len(P[i][0] & P[j][1]) <= 2] for i in range(m)]
            comps = sccs(m, adj); res = [block_ok(P, C, n) for C in comps]
            ok = all(r is not None for r in res)
            a_tot[("whole:" + str(whole), "scc_all_ok" if ok else "scc_fail")] += 1
            if not ok:
                bad = [len(C) for C, r in zip(comps, res) if r is None]
                print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=k, m=m, used=len(X), ncomp=len(comps), bad_block_sizes=bad)))
    print("non-restricted families:", n_fam, dict(a_tot))

def block_ok2(P, C, n):
    """Theorem O' (K any n-set): every T_i is inside K, or misses K while calT_K is nonempty,
    or meets K in a point of U_K = union of calT_K; and D_K is acyclic."""
    r = block_ok(P, C, n)
    if r: return r
    X = sorted(set().union(*[P[i][0] | P[i][1] for i in C])); Ts = [P[i][0] & P[i][1] for i in C]
    for K in itertools.combinations(X, n):
        K = set(K); TK = [T for T in set(Ts) if T <= K]; UK = set().union(*TK) if TK else set()
        if not all(T <= K or (not (T & K) and TK) or (len(T & K) == 1 and (T & K) <= UK) for T in Ts): continue
        E = [(i, j) for i in C for j in C if i != j and len(P[i][0] & P[j][1]) <= 2 and (P[i][0] & P[j][1]) - K]
        if acyclic(C, E): return "O'"
    return None
