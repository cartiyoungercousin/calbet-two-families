"""|Pi_P| = 1 failures: list the closed walks through p (x-label w, beta-monomial mu) for each orientation.
Failure <=> for every w: #walks with mu = 1 is odd and every other mu occurs an even number of times.
usage: walks.py fam.jsonl idx pairs(comma list of x)"""
import sys, json
from collections import Counter, defaultdict
fz = frozenset
d = [json.loads(l) for l in open(sys.argv[1])][int(sys.argv[2])]
F = [(fz(A), fz(B)) for A, B in d["family"]]
N = max(max(A | B) for A, B in F) + 1
W2 = lambda i, j: (lambda w: w if len(w) == 2 else None)(i[0] & j[1])
Q = lambda u: fz((u, u ^ 1))
def cls(u, x):
    xp = x ^ 1; A, B = u
    if A & B == fz((x, xp)): return "Pi"
    if x in A - B and xp in B - A: return "al"
    if x in B - A and xp in A - B: return "be"
    return "o"
for x in map(int, sys.argv[3].split(",")):
    xp = x ^ 1
    p = [u for u in F if cls(u, x) == "Pi"]; assert len(p) == 1; p = p[0]
    al = [u for u in F if cls(u, x) == "al"]; be = [u for u in F if cls(u, x) == "be"]
    walks = defaultdict(list)
    for j in al:
        if W2(p, j) and W2(j, p):
            (u,) = W2(p, j) - {xp}; (v,) = W2(j, p) - {x}
            walks[v].append(("al", "1" if u in (j[0] & j[1]) else f"Q({u})/T"))
    for l in be:
        if W2(p, l) and W2(l, p):
            (u,) = W2(p, l) - {x}; (v,) = W2(l, p) - {xp}
            walks[u].append(("be", "1" if v in (l[0] & l[1]) else f"Q({v})/T"))
    for j in al:
        if not W2(p, j): continue
        for l in be:
            if W2(j, l) and W2(l, p) and W2(l, j) is not None or (W2(j, l) and W2(l, p)):
                if not (W2(j, l) and W2(l, p)): continue
                (u,) = W2(p, j) - {xp}; (w,) = W2(j, l) - {x}; (v,) = W2(l, p) - {xp}
                num = sorted([tuple(sorted(Q(u))), tuple(sorted(Q(v)))]); den = sorted([tuple(sorted(j[0] & j[1])), tuple(sorted(l[0] & l[1]))])
                walks[w].append(("ab", "1" if num == den else "mono"))
    (r,) = set(range(N)) - p[0] - p[1]
    print(f"orientation x={x}: p S={sorted(p[0]-p[1])} C={sorted(p[1]-p[0])} r={r};  |al|={len(al)} |be|={len(be)}")
    for w in sorted(set(range(N)) - {x, xp}):
        c = Counter(walks[w]); ones = sum(v for (t, m), v in c.items() if m == "1")
        print(f"   w={w:2d} ({'r' if w == r else 'rbar' if w == r ^ 1 else 'S' if w in p[0] else 'C'}): ratio-1 walks {ones} "
              f"[al {c[('al','1')]}, be {c[('be','1')]}, ab {c[('ab','1')]}], other {sum(v for (t, m), v in c.items() if m != '1')}")
