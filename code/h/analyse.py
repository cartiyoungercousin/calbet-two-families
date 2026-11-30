"""Agent H: structural statistics of excess cores: nu(T-graph), Theorem U*_e (H = 𝒯, any order),
non-U points, arcs."""
import os, sys, json
import networkx as nx
HH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HH, "..", "f"))
from fcommon import *
from collections import Counter


def nu(edges, drop=0):
    G = nx.Graph(); G.add_edges_from((tuple(elems(e))) for e in edges if not (e & drop))
    return len(nx.max_weight_matching(G, maxcardinality=True))


def ustar_e(items, a, b):
    """U = X, 2 nu(T) <= n, and every T - R_i keeps a maximum matching."""
    n = a + b - 2; X = X_of(items); U = U_of(items)
    Ts = {A & B for A, B in items}
    v = nu(Ts)
    if 2 * v > n: return False, v
    return all(nu(Ts, X & ~(A | B)) == v for A, B in items), v


if __name__ == "__main__":
    path = sys.argv[1]
    agg = Counter()
    for l in open(path):
        c = json.loads(l)
        it = [(bits(A), bits(B)) for A, B in c["items"]]
        a, b = c["a"], c["b"]; n = a + b - 2
        X = X_of(it); U = U_of(it)
        ok, v = ustar_e(it, a, b)
        key = (a, b, pc(X) - n, pc(X & ~U), "2nu<=n" if 2 * v <= n else "2nu>n", "U*e" if ok and U == X else "")
        agg[key] += 1
    for k, v in sorted(agg.items()): print(k, v)
