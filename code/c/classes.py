"""Which stored non-restricted families satisfy (U) U subset Y_i for all i [Theorem U], or (C1) the
M'-support digraph D (i->j iff i!=j, S_i & C_j = {}, some P in calT disjoint from S_i u C_j) is acyclic?"""
import sys, json
from collections import Counter
def acyclic(m, E):
    indeg = [0] * m
    for i, j in E: indeg[j] += 1
    st = [v for v in range(m) if indeg[v] == 0]; seen = 0; adj = [[] for _ in range(m)]
    for i, j in E: adj[i].append(j)
    while st:
        v = st.pop(); seen += 1
        for w in adj[v]:
            indeg[w] -= 1
            if indeg[w] == 0: st.append(w)
    return seen == m
tot = Counter()
for fn in sys.argv[1:]:
    d = json.load(open(fn)); a, b = d["a"], d["b"]; n = a + b - 2
    for ent in (d["families"] if "families" in d else [dict(family=d["family"])]):
        P = [(frozenset(A), frozenset(B)) for A, B in ent["family"]]; m = len(P)
        if len(set().union(*[A | B for A, B in P])) <= n: continue
        S = [A - B for A, B in P]; C = [B - A for A, B in P]; T = [A & B for A, B in P]; cls = set(T)
        U = set().union(*T)
        hu = all(U <= (A | B) for A, B in P)
        E = [(i, j) for i in range(m) for j in range(m) if i != j and not (S[i] & C[j]) and any(not (Q & (S[i] | C[j])) for Q in cls)]
        tot[("U" if hu else "-", "C1" if acyclic(m, E) else "-")] += 1
print(dict(tot))
