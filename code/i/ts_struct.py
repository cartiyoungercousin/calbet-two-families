"""Structure of the pivot + modified-test matrix: strong components of its support digraph
(off-diagonal nonzeros), whether triangular, which classes the big components contain."""
import sys, random
import networkx as nx
from testsets import *
fams = load_sat(); rng = random.Random(0); rng.shuffle(fams)
for name, items, a, b in fams[:int(sys.argv[1])]:
    s = S(items); X = s.X
    best = None
    for x in range(s.N):
        G, v = pivot_Gv(s, x, rng)
        tests = []
        for (A, B), T in zip(items, s.T):
            if (T >> x) & 1:
                w = rng.choice(elems(A & ~T)); y = rng.choice(elems(X & ~A))
                tests.append((A & ~((1 << x) | (1 << w))) | (1 << y))
            else:
                tests.append(X & ~B)
        M = matrix(items, tests, G, v)
        D = nx.DiGraph(); D.add_nodes_from(range(s.m))
        D.add_edges_from((i, j) for i in range(s.m) for j in range(s.m) if i != j and M[i, j])
        comps = [c for c in nx.strongly_connected_components(D) if len(c) > 1]
        IP = [i for i in range(s.m) if (s.T[i] >> x) & 1]
        dz = sum(1 for i in range(s.m) if not M[i, i])
        d = gf.det(M) != 0
        print(name, "x", x, "|IP|", len(IP), "det", d, "zero diag", dz, "nontriv comps", [len(c) for c in comps],
              "IP in comps", [sum(1 for i in c if i in IP) for c in comps])
    print()
