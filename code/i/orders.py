"""Theorem C with E = forward-only pairs of an item order sigma.  Test canonical orders:
sort by pi(A_i) (+ tie-break), pi super-increasing for a point order; also pi(B_i), pi(A_i)+pi(r_i)."""
import sys, random
from icommon import *
from collections import Counter, defaultdict
import networkx as nx


def cond_i(s, E):
    H = nx.Graph(); H.add_nodes_from(range(s.N))
    for e in list(s.Ts) + list(E):
        H.add_edge(*elems(e))
    for P in s.Ts:
        p, q = elems(P)
        H.remove_edge(p, q)
        ok = nx.has_path(H, p, q)
        H.add_edge(p, q)
        if not ok:
            return False
    return True


def fwd_only(s, pos):
    return [e for e, L in s.lab.items() if all(pos[i] < pos[j] for i, j in L)]


def order_by(key, m, rng):
    idx = list(range(m)); rng.shuffle(idx)
    idx.sort(key=key)
    pos = [0] * m
    for k, i in enumerate(idx):
        pos[i] = k
    return pos


fams = load_sat(); rng = random.Random(0); rng.shuffle(fams)
agg = defaultdict(Counter)
NTRY = int(sys.argv[2]) if len(sys.argv) > 2 else 20
for name, items, a, b in fams[:int(sys.argv[1])]:
    s = S(items); k = (a, b); agg[k]["fams"] += 1
    found = Counter()
    for tr in range(NTRY):
        perm = list(range(s.N)); rng.shuffle(perm)
        w = [1 << (perm[x] * 1) for x in range(s.N)]   # super-increasing (base 2) point weights
        def piS(S_):
            return sum(w[x] for x in elems(S_))
        for nm, key in (("A", lambda i: piS(items[i][0])), ("B", lambda i: piS(items[i][1])),
                        ("Ar", lambda i: piS(items[i][0]) + w[s.r[i]])):
            pos = order_by(key, s.m, rng)
            for rev in (False, True):
                p2 = [s.m - 1 - x for x in pos] if rev else pos
                if cond_i(s, fwd_only(s, p2)):
                    found[nm + ("-" if rev else "+")] += 1
        prand = order_by(lambda i: 0, s.m, rng)
        if cond_i(s, fwd_only(s, prand)):
            found["random"] += 1
    for key_, v in found.items():
        agg[k][key_] += (v > 0)
for k in agg:
    print(k, dict(agg[k]))
