"""For swapped-star failures: shortest cycle length per (x, s), and the class pattern."""
import sys, json
import networkx as nx
from swapstar import *
from collections import Counter
fails = [json.loads(l)["name"] for l in open(os.path.join(HERE, "logs", "swapstar_all.jsonl")) if json.loads(l)["ngood"] == 0]
fams = {n: (it, a, b) for n, it, a, b in load_sat()}
c = Counter(); cl = Counter()
for name in fails[:int(sys.argv[1])]:
    items, a, b = fams[name]; s = S(items); pm = partner_map(s)
    for x in range(s.N):
        xp = pm[x]
        def cls(i):
            A, B = items[i]
            st = lambda z: "T" if (s.T[i] >> z) & 1 else "S" if (A >> z) & 1 else "C" if (B >> z) & 1 else "R"
            return st(x) + st(xp)
        for sp in range(s.N):
            if sp in (x, xp):
                continue
            E = E_swap(s, x, sp, False)
            D = nx.DiGraph(); D.add_edges_from(ij for e in E for ij in s.lab.get(e, []))
            cyc = nx.find_cycle(D) if not nx.is_directed_acyclic_graph(D) else None
            # shortest cycle through an x's-arc
            best = None
            for (i, j) in s.lab.get((1 << xp) | (1 << sp), []):
                try:
                    p = nx.shortest_path(D, j, i)
                    if best is None or len(p) < len(best):
                        best = p
                except nx.NetworkXNoPath:
                    pass
            c[len(best) if best else None] += 1
            if best and len(best) <= 2:
                cl[tuple(cls(i) for i in best)] += 1
print(c); print(cl.most_common(10))
