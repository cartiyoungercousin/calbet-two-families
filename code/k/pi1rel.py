"""|Pi|=1: GF(2) linear relations among excursion-count parities (beta = 1).
Features: 1, s=|S_p|, Na*, Nb*, X_S, X_C, X_r (alpha->beta excursions by label class), Y_S, Y_C, Y_r (beta->alpha, x')."""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam
from gf2m0 import partner_map

def feats(sub, x, p):
    pm = partner_map(sub); xp = pm[x]
    al = [i for i in range(sub.m) if x in sub.S[i] and xp in sub.C[i]]
    be = [i for i in range(sub.m) if x in sub.C[i] and xp in sub.S[i]]
    L = lambda i, j: (lambda W: W if len(W) == 2 else None)(sub.W(i, j))
    Sp, Cp = sub.S[p], sub.C[p]
    cls = lambda w: "S" if w in Sp else ("C" if w in Cp else "r")
    f = dict(Na=0, Nb=0, XS=0, XC=0, Xr=0, YS=0, YC=0, Yr=0)
    for j in al:
        if L(p, j) and L(j, p): f["Na"] += 1
    for l in be:
        if L(p, l) and L(l, p): f["Nb"] += 1
    for j in al:
        for l in be:
            if L(p, j) and L(j, l) and L(l, p):
                (w,) = L(j, l) - {x}; f["X" + cls(w)] += 1
            if L(p, l) and L(l, j) and L(j, p):
                (w,) = L(l, j) - {xp}; f["Y" + cls(w)] += 1
    f["s"] = len(Sp); f["one"] = 1
    return f

if __name__ == "__main__":
    keys = ["one", "s", "Na", "Nb", "XS", "XC", "Xr", "YS", "YC", "Yr"]
    rows = set()
    for fn in sys.argv[2:]:
        for ln, line in enumerate(open(fn)):
            if ln >= int(sys.argv[1]): break
            fam = Fam(json.loads(line)["family"]); pm = partner_map(fam); seen = set()
            for x in fam.X:
                P = frozenset((x, pm[x]))
                if P in seen: continue
                seen.add(P)
                for p in [i for i in range(fam.m) if fam.T[i] == P]:
                    keep = [i for i in range(fam.m) if fam.T[i] != P or i == p]
                    sub = Fam([fam.items[i] for i in keep]); pp = keep.index(p)
                    f = feats(sub, x, pp)
                    rows.add(tuple(f[k] % 2 for k in keys))
    # kernel of the row set: relations c with c.row = 0 for all rows
    import itertools
    rel = []
    for c in itertools.product([0, 1], repeat=len(keys)):
        if any(c) and all(sum(ci * ri for ci, ri in zip(c, r)) % 2 == 0 for r in rows):
            rel.append([k for k, ci in zip(keys, c) if ci])
    print("distinct parity patterns", len(rows)); print("relations", rel)
