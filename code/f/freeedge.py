"""Agent F: order-free test for U = X, |X| = n+1 cores: H0 = 𝒯 + {pairs that label no pair arc}.
If every r in R has a perfect matching of X - r (odd |X|) / is missed by a max matching (any parity, plus no PM
for even |X|), Proposition 4 applies with ANY order."""
import sys, json
import networkx as nx
from fcommon import *
from critP import arcs_labels
from itertools import combinations


def graphs(items):
    X = X_of(items); pts = elems(X)
    Ts = {A & B for A, B in items}
    lab = arcs_labels(items)
    H0 = nx.Graph(); H0.add_nodes_from(pts)
    Tg = nx.Graph(); Tg.add_nodes_from(pts)
    for e in Ts:
        H0.add_edge(*elems(e)); Tg.add_edge(*elems(e))
    for x, y in combinations(pts, 2):
        e = (1 << x) | (1 << y)
        if e not in Ts and e not in lab:
            H0.add_edge(x, y)
    return Tg, H0


def missed_by_max(G, r):
    nu = len(nx.max_weight_matching(G, maxcardinality=True))
    G2 = G.copy(); G2.remove_node(r)
    return len(nx.max_weight_matching(G2, maxcardinality=True)) == nu, nu


if __name__ == "__main__":
    agg = {}
    for path in sys.argv[1:]:
        for l in open(path):
            r = json.loads(l)
            for c in r["cores"]:
                if c["nonU"] or c["excess"] != 1:
                    continue
                items = [(bits(A), bits(B)) for A, B in c["items"]]
                X = X_of(items); N = pc(X)
                R = sorted({elems(X & ~(A | B))[0] for A, B in items})
                Tg, H0 = graphs(items)
                res = []
                for G in (Tg, H0):
                    ok = all(missed_by_max(G, rr)[0] for rr in R)
                    nu = len(nx.max_weight_matching(G, maxcardinality=True))
                    if N % 2 == 0 and 2 * nu == N:
                        ok = False
                    res.append(ok)
                key = (c["a"], c["b"], N % 2, tuple(res))
                agg[key] = agg.get(key, 0) + 1
    for k, v in sorted(agg.items()):
        print("(a,b,|X| mod 2,(T-only ok, T+free ok))", k, v)
