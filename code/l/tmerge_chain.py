"""Iterated T-merge (Lemma L4) down to excess 1, then classify by the refereed e = 1 results:
 e = 0 -> Theorem R;  e = 1, U != X -> Corollary O1;  e = 1, U = X, T not a PM -> Theorem Q#;
 e = 1, U = X, PM -> Hole 1 (open).  DFS over merge choices (bounded)."""
import sys, json
from collections import Counter
from llib import el, bm, pc, valid
from tmerge import tmerge_pairs
def info(items):
    X = U = 0
    for A, B in items: X |= A | B; U |= A & B
    a = pc(items[0][0]); b = pc(items[0][1]); n = a + b - 2
    Ts = set(A & B for A, B in items)
    deg = Counter()
    for T in Ts:
        for u in el(T): deg[u] += 1
    pm = all(v == 1 for v in deg.values())
    return pc(X) - n, U == X, pm
def classify(items):
    e, UX, pm = info(items)
    if e <= 0: return "R"
    if e == 1:
        if not UX: return "O1"
        return "Qsharp" if not pm else "Hole1"
    return None
def merge(items, y, z):
    out = []
    for A, B in items:
        A2 = (A & ~(1 << z)) | ((1 << y) if (A >> z) & 1 else 0)
        B2 = (B & ~(1 << z)) | ((1 << y) if (B >> z) & 1 else 0)
        out.append((A2, B2))
    return out
def best(items, budget):
    c = classify(items)
    if c: return c, 0
    if budget[0] <= 0: return "stuck_e%d" % info(items)[0], 0
    budget[0] -= 1
    res = None
    for (y, z) in tmerge_pairs(items):
        r, d = best(merge(items, y, z), budget)
        if r in ("R", "O1", "Qsharp"): return r, d + 1
        if res is None or (r == "Hole1"): res = (r, d + 1)
    return res if res else ("stuck_e%d" % info(items)[0], 0)
if __name__ == "__main__":
    for p in sys.argv[1:]:
        agg = Counter()
        for l in open(p):
            r = json.loads(l)
            if "items" not in r: continue
            items = [(bm(A), bm(B)) for A, B in r["items"]]
            e0 = info(items)[0]
            res, d = best(items, [200])
            agg[(e0, res)] += 1
        print(p.split("/")[-1], dict(sorted(agg.items())), flush=True)
