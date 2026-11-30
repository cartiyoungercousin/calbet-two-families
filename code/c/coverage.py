"""Union coverage of the proved sufficient conditions on stored non-restricted valid families:
C1 (acyclic M'-arrows), U (Theorem U), O (Theorem O with the SCC reduction; blocks may use R/U/O)."""
import sys, json
from collections import Counter
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from thmO import sccs, block_ok, block_ok2 as block_ok, acyclic
tot = Counter()
for fn in sys.argv[1:]:
    d = json.load(open(fn)); a, b = d["a"], d["b"]; n = a + b - 2
    for ent in d["families"] if "families" in d else [dict(family=d["family"])]:
        P = [(frozenset(A), frozenset(B)) for A, B in ent["family"]]; m = len(P)
        if len(set().union(*[A | B for A, B in P])) <= n: continue
        S = [A - B for A, B in P]; C = [B - A for A, B in P]; T = [A & B for A, B in P]; cls = set(T)
        E = [(i, j) for i in range(m) for j in range(m) if i != j and not (S[i] & C[j]) and any(not (Q & (S[i] | C[j])) for Q in cls)]
        c1 = acyclic(range(m), E)
        adj = [[j for j in range(m) if j != i and len(P[i][0] & P[j][1]) <= 2] for i in range(m)]
        o = all(block_ok(P, Cc, n) is not None for Cc in sccs(m, adj))
        tot[("C1" if c1 else "-") + "/" + ("O" if o else "-")] += 1
print(dict(tot), "total", sum(tot.values()))
