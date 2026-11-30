import sys, json
from itertools import combinations
from collections import Counter
def stats(F, N):
    F = [(set(A), set(B)) for A, B in F]
    labs = Counter()
    for A, B in F:
        for C, D in F:
            W = A & D
            if len(W) == 2: labs[frozenset(W)] += 1
    non = [frozenset(p) for p in combinations(range(N), 2) if p[0] // 2 != p[1] // 2]
    T = Counter(tuple(sorted(A & B)) for A, B in F)
    spl = {P: sum(1 for A, B in F if (P[0] in A - B and P[1] in B - A) or (P[1] in A - B and P[0] in B - A)) for P in T}
    return dict(m=len(F), saturated=all(p in labs for p in non), free=sum(p not in labs for p in non), t=dict((str(k), v) for k, v in T.items()),
                split=dict((str(k), v) for k, v in spl.items()))
if __name__ == "__main__":
    d = json.load(open(sys.argv[1])); N = int(sys.argv[2])
    recs = d if isinstance(d, list) else [d]
    for r in recs: print(json.dumps(stats(r["family"], N)))
