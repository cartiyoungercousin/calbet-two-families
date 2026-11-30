"""List stored non-restricted families covered neither by C1 nor by Theorem O' (with SCCs)."""
import sys, json
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from thmO import sccs, block_ok2, acyclic
for fn in sys.argv[1:]:
    d = json.load(open(fn)); a, b = d["a"], d["b"]; n = a + b - 2
    for k, ent in enumerate(d["families"] if "families" in d else [dict(family=d["family"])]):
        P = [(frozenset(A), frozenset(B)) for A, B in ent["family"]]; m = len(P)
        X = set().union(*[A | B for A, B in P])
        if len(X) <= n: continue
        S = [A - B for A, B in P]; C = [B - A for A, B in P]; T = [A & B for A, B in P]; cls = set(T)
        E = [(i, j) for i in range(m) for j in range(m) if i != j and not (S[i] & C[j]) and any(not (Q & (S[i] | C[j])) for Q in cls)]
        if acyclic(range(m), E): continue
        adj = [[j for j in range(m) if j != i and len(P[i][0] & P[j][1]) <= 2] for i in range(m)]
        comps = sccs(m, adj); bad = [Cc for Cc in comps if block_ok2(P, Cc, n) is None]
        if bad:
            U = set().union(*T)
            print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=k, a=a, b=b, m=m, N=len(X), U=len(U), bad_blocks=[len(c) for c in bad])))
