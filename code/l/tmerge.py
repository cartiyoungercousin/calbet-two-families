"""Lemma L4 (T-merge): find y != y' with no Y_i containing both and no label {y,t} with {y',t} in T
(or {y}, when y' in U; and symmetric).  The merged family (y' -> y) is then valid of the same type
and size on |X|-1 points.  Every hit is re-checked literally."""
import sys, json
from collections import Counter
from llib import el, bm, pc, valid
def tmerge_pairs(items):
    X = 0; U = 0
    for A, B in items: X |= A | B; U |= A & B
    Ts = set(A & B for A, B in items)
    labels = set()
    for i, (A, _) in enumerate(items):
        for j, (_, B) in enumerate(items):
            if i != j and pc(A & B) <= 2: labels.add(A & B)
    out = []
    pts = el(X)
    for a in range(len(pts)):
        for b in range(a + 1, len(pts)):
            y, z = pts[a], pts[b]
            Q = (1 << y) | (1 << z)
            if any((A | B) & Q == Q for A, B in items): continue
            bad = False
            for (p, q) in ((y, z), (z, y)):
                for T in Ts:
                    if (T >> q) & 1:
                        t = T & ~(1 << q)
                        if ((1 << p) | t) in labels: bad = True
                if (U >> q) & 1 and (1 << p) in labels: bad = True
            if bad: continue
            mi = []
            for A, B in items:
                A2 = (A & ~(1 << z)) | ((1 << y) if (A >> z) & 1 else 0)
                B2 = (B & ~(1 << z)) | ((1 << y) if (B >> z) & 1 else 0)
                mi.append((A2, B2))
            assert valid(mi), "T-merge produced invalid family"
            out.append((y, z))
    return out
if __name__ == "__main__":
    agg = Counter()
    for p in sys.argv[1:]:
        for l in open(p):
            r = json.loads(l)
            if "items" not in r: continue
            items = [(bm(A), bm(B)) for A, B in r["items"]]
            X = 0; U = 0
            for A, B in items: X |= A | B; U |= A & B
            prs = tmerge_pairs(items)
            nonU = [pp for pp in prs if not ((U >> pp[0]) & 1 or (U >> pp[1]) & 1)]
            agg[(p.split("/")[-1], "Tmerge" if prs else "none", "classical" if nonU else "-")] += 1
    for k in sorted(agg): print(k, agg[k])
