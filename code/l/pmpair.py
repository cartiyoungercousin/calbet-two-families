"""PM pair-out combinatorial certificate test (Theorem L3 candidate)."""
import sys, json
from collections import Counter
from llib import el, bm, pc
def analyse(items, X):
    Ts = sorted(set(A & B for A, B in items))
    partner = {}
    for P in Ts:
        u, w = el(P); partner[u] = w; partner[w] = u
    if len(partner) != len(X) or any(sum(1 for P in Ts if (P >> u) & 1) != 1 for u in X):
        return None
    res = {}
    for P in Ts:
        x, y = el(P)
        Om = P
        J = [i for i, (A, B) in enumerate(items) if (A & Om) and (B & Om)]
        Z = {x: set(), y: set()}
        for i in J:
            for j in J:
                if i == j: continue
                W = items[i][0] & items[j][1]
                if pc(W) != 2: continue
                WO = W & Om
                if pc(WO) == 1:
                    z = el(WO)[0]; u = el(W & ~Om)[0]; Z[z].add(u)
        Xm = 0
        for A, B in items: Xm |= A | B
        ok = {}
        for z in (x, y):
            Zbar = {partner[u] for u in Z[z]}
            bad = [i for i in J if set(el(Xm & ~(items[i][0] | items[i][1]))) <= Zbar]
            ok[z] = len(bad)
        res[(x, y)] = (len(J), len(Z[x]), len(Z[y]), ok[x], ok[y])
    return res
if __name__ == "__main__":
    agg = Counter()
    for p in sys.argv[1:]:
        for l in open(p):
            r = json.loads(l)
            items = [(bm(A), bm(B)) for A, B in r["items"]]
            X = sorted(set(x for A, B in r["items"] for x in A + B))
            res = analyse(items, X)
            if res is None: continue
            nP = len(res); okP = sum(1 for v in res.values() if v[3] == 0 or v[4] == 0)
            agg[("allP" if okP == nP else ("someP" if okP else "noP"))] += 1
            if okP < nP and agg["printed"] < 3:
                agg["printed"] += 1
                print(r["m"], {k: v for k, v in res.items()})
    print(dict(agg))
