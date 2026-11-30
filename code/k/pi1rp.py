"""|Pi|=1: joint distribution of (N^x(r_p) mod 2, N^x'(r_p) mod 2) and of per-orientation failure."""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam
from collections import Counter
from gf2m0 import partner_map

def counts(sub, x, p):
    pm = partner_map(sub); xp = pm[x]
    cl = {}
    for i in range(sub.m):
        if i == p: cl[i] = "Pi"
        elif x in sub.S[i] and xp in sub.C[i]: cl[i] = "al"
        elif x in sub.C[i] and xp in sub.S[i]: cl[i] = "be"
    L = lambda i, j: (lambda W: W if len(W) == 2 else None)(sub.W(i, j))
    c = Counter()
    for j in cl:
        if cl[j] == "al" and L(p, j) and L(j, p): (v,) = L(j, p) - {x}; c[v] += 1
        if cl[j] == "be" and L(p, j) and L(j, p): (u,) = L(p, j) - {x}; c[u] += 1
    for j in cl:
        if cl[j] != "al" or not L(p, j): continue
        for l in cl:
            if cl[l] == "be" and L(j, l) and L(l, p): (w,) = L(j, l) - {x}; c[w] += 1
    return c

if __name__ == "__main__":
    st = Counter()
    for fn, lim in ((sys.argv[1], int(sys.argv[2])),):
        for ln, line in enumerate(open(fn)):
            if ln >= lim: break
            fam = Fam(json.loads(line)["family"]); pm = partner_map(fam); seen = set()
            for x in fam.X:
                P = frozenset((x, pm[x]))
                if P in seen: continue
                seen.add(P)
                for p in [i for i in range(fam.m) if fam.T[i] == P]:
                    keep = [i for i in range(fam.m) if fam.T[i] != P or i == p]
                    sub = Fam([fam.items[i] for i in keep]); pp = keep.index(p)
                    (rp,) = sub.R[pp]; K = [w for w in sub.X if w not in P]
                    c1 = counts(sub, x, pp); c2 = counts(sub, pm[x], pp)
                    f1 = all(c1[w] % 2 for w in K); f2 = all(c2[w] % 2 for w in K)
                    st[("rp_odd", c1[rp] % 2, c2[rp] % 2)] += 1
                    st[("fail", f1, f2)] += 1
    print(sorted(st.items()))
