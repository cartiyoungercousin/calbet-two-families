r"""Agent H: which n-sets K satisfy Theorem O' (whole family) for excess cores; relation of X\K to
the R_i = X\Y_i and to the T-pairs; arcs of D_K."""
import os, sys, json
from itertools import combinations
HH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HH, "..", "f"))
from fcommon import *
from collections import Counter


def acyc(m, E):
    indeg = [0] * m; adj = [[] for _ in range(m)]
    for i, j in E: adj[i].append(j); indeg[j] += 1
    st = [v for v in range(m) if indeg[v] == 0]; seen = 0
    while st:
        v = st.pop(); seen += 1
        for w in adj[v]:
            indeg[w] -= 1
            if indeg[w] == 0: st.append(w)
    return seen == m


def good_Ks(items, n):
    X = X_of(items); Ts = [A & B for A, B in items]; m = len(items)
    out = []
    for Kl in combinations(elems(X), n):
        K = bits(Kl)
        TK = [T for T in set(Ts) if T & ~K == 0]
        UK = 0
        for T in TK: UK |= T
        if not all((T & ~K == 0) or ((T & K == 0) and TK) or (pc(T & K) == 1 and (T & K & ~UK) == 0) for T in Ts):
            continue
        E = [(i, j) for i in range(m) for j in range(m) if i != j and pc(items[i][0] & items[j][1]) <= 2
             and (items[i][0] & items[j][1]) & ~K]
        out.append((K, len(E), acyc(m, E)))
    return out


if __name__ == "__main__":
    agg = Counter()
    for l in open(sys.argv[1]):
        c = json.loads(l)
        it = [(bits(A), bits(B)) for A, B in c["items"]]
        it, a, b = norm_type(it, c["a"], c["b"])
        n = a + b - 2; X = X_of(it); U = U_of(it)
        Rs = {X & ~(A | B) for A, B in it}; Ts = {A & B for A, B in it}
        gk = good_Ks(it, n)
        ok = [(K, e) for K, e, ac in gk if ac]
        tags = Counter()
        for K, e in ok:
            out = X & ~K
            tags["R_i" if out in Rs else "notR"] += 1
            tags["T" if out in Ts else "notT"] += 1
            tags["arcs0" if e == 0 else "arcs>0"] += 1
        agg[(U == X, pc(X) - n, len(ok) > 0, "allR" if ok and tags["notR"] == 0 else "", "someR" if tags["R_i"] else "noR",
             "some0arc" if tags["arcs0"] else "")] += 1
    for k, v in sorted(agg.items(), key=str): print(k, v)
