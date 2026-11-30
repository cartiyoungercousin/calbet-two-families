"""Support digraph of the projected matrix M (generic vectors, generic lam):
i -> j (i != j) iff some P in 𝒯 with P, S_j, C_i pairwise disjoint.  If this digraph is acyclic,
M is triangular after reordering, hence nonsingular (diagonal entries are nonzero polynomials).
Functions return (num_arcs, acyclic?)."""
import json, sys
def trip(fam):
    out = []
    for A, B in fam:
        A, B = set(A), set(B); T = A & B; out.append((frozenset(A - T), frozenset(T), frozenset(B - T)))
    return out
def digraph(fam):
    tr = trip(fam); Ts = set(t for _, t, _ in tr); m = len(tr); adj = {i: [] for i in range(m)}
    for i in range(m):
        Ci = tr[i][2]
        for j in range(m):
            if i == j: continue
            Sj = tr[j][0]
            if Sj & Ci: continue
            if any(not (P & Sj) and not (P & Ci) for P in Ts): adj[i].append(j)
    return adj
def acyclic(adj):
    indeg = {v: 0 for v in adj}
    for v in adj:
        for w in adj[v]: indeg[w] += 1
    st = [v for v in adj if indeg[v] == 0]; seen = 0
    while st:
        v = st.pop(); seen += 1
        for w in adj[v]:
            indeg[w] -= 1
            if indeg[w] == 0: st.append(w)
    return seen == len(adj)
if __name__ == "__main__":
    for fn in sys.argv[1:]:
        d = json.load(open(fn)); adj = digraph(d['family'])
        print(fn.replace(chr(92), '/').split('/')[-1], 'm', len(adj), 'arcs', sum(map(len, adj.values())), 'acyclic', acyclic(adj))
