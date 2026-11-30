r"""Families with |U| <= n: for each K containing U, compute the K-digraph D_K (arcs i->j iff
|A_i & B_j| <= 2 and A_i & B_j not inside K), its strong components, and |O| = |X \ K|.
Reports families where no K containing U gives an acyclic D_K (Theorem O fails for all such K)."""
import json
from itertools import combinations
from common import *

def comps(m, arcs):
    adj = {i: [] for i in range(m)}
    for i, j in arcs: adj[i].append(j)
    # Kosaraju
    order, seen = [], set()
    def dfs(u):
        st = [(u, iter(adj[u]))]; seen.add(u)
        while st:
            v, it = st[-1]
            nxt = next((w for w in it if w not in seen), None)
            if nxt is None:
                st.pop(); order.append(v)
            else:
                seen.add(nxt); st.append((nxt, iter(adj[nxt])))
    for u in range(m):
        if u not in seen: dfs(u)
    radj = {i: [] for i in range(m)}
    for i, j in arcs: radj[j].append(i)
    comp = {}; out = []
    for u in reversed(order):
        if u in comp: continue
        c = [u]; comp[u] = u; st = [u]
        while st:
            v = st.pop()
            for w in radj[v]:
                if w not in comp: comp[w] = u; c.append(w); st.append(w)
        out.append(sorted(c))
    return [c for c in out if len(c) > 1]

if __name__ == "__main__":
    res = []
    for name, a, b, items in load_all():
        n = a + b - 2; fam = Fam(items); X = fam.X(); U = fam.U()
        if pc(X) == n or pc(U) > n: continue
        best = None
        for add in combinations(elems(X & ~U), n - pc(U)):
            K = U | bits(add)
            arcs = [(i, j) for i in range(len(items)) for j in range(len(items)) if i != j
                    and pc(items[i][0] & items[j][1]) <= 2 and (items[i][0] & items[j][1] & ~K)]
            cs = comps(len(items), arcs)
            key = sum(len(c) for c in cs)
            if best is None or key < best[0]:
                best = (key, elems(X & ~K), [len(c) for c in cs])
        res.append(dict(name=name, a=a, b=b, m=len(items), X=pc(X), U=pc(U), O=pc(X) - n, cyc=best[0], outK=best[1], comps=best[2]))
    with open("logs/supU_survey.jsonl", "w") as fo:
        for r in res: fo.write(json.dumps(r) + "\n")
    from collections import Counter
    print("families |U|<=n non-restricted:", len(res))
    print("Theorem O covers (some K>=U acyclic):", sum(r["cyc"] == 0 for r in res))
    print(Counter((r["O"], r["cyc"] > 0) for r in res))
    for r in sorted(res, key=lambda r: (r["O"], r["m"])):
        if r["cyc"]: print(r)
