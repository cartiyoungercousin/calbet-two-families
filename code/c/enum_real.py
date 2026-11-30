"""List all realizations (sigma, labels) of det M' for a small family, grouped by label-count vector."""
import sys, json
from itertools import permutations, product
from collections import defaultdict
d = json.load(open(sys.argv[1])); fam = d["family"]
P = [(frozenset(A), frozenset(B)) for A, B in fam]; m = len(P)
S = [A - B for A, B in P]; C = [B - A for A, B in P]; T = [A & B for A, B in P]
cls = sorted(set(T), key=sorted)
for i in range(m): print(i, "S", sorted(S[i]), "T", sorted(T[i]), "C", sorted(C[i]))
lab = lambda i, j: [t for t, Q in enumerate(cls) if not (S[i] & C[j]) and not (Q & S[i]) and not (Q & C[j])]
print("label sets L(i,j):"); [print(i, j, [sorted(cls[t]) for t in lab(i, j)]) for i in range(m) for j in range(m) if lab(i, j)]
groups = defaultdict(list)
for sg in permutations(range(m)):
    for labs in product(*[lab(i, sg[i]) for i in range(m)]):
        key = tuple(sorted(labs)); Z = tuple(sorted(tuple(sorted(S[i] | cls[labs[i]] | C[sg[i]])) for i in range(m)))
        groups[key].append((sg, labs, Z))
for k, v in groups.items():
    print("count", [sorted(cls[t]) for t in k], "realizations", len(v))
    for sg, labs, Z in v: print("   sigma", sg, "Zs", Z)
