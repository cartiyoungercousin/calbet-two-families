r"""NL-U search: alternating G on U (= union of T's) with
  G = 0 on U-cross pairs  W = A_i & B_j  (i != j, |W| = 2, W subset U),
  G != 0 on every T-edge,
  rank G[Y_i & U, U] = rank G for all i   (Y_i = A_i | B_i).
Non-U elements go to the radical of F.  If found, M is diagonal => |I| <= g (Lemma R).
Search: support = T + random subset of allowed U-pairs (various densities) + greedy repair."""
import sys, json, random
from itertools import combinations
from gf import rnd, rank
from check import check

def analyse(fam, a, b, tries=300, seed=0):
    rng = random.Random(seed); random.seed(seed)
    P = [(frozenset(A), frozenset(B)) for A, B in fam]
    T = {A & B for A, B in P}
    U = sorted(set().union(*T)); ix = {u: t for t, u in enumerate(U)}
    cross = set()
    for i, (Ai, Bi) in enumerate(P):
        for j, (Aj, Bj) in enumerate(P):
            if i != j:
                W = Ai & Bj
                if len(W) == 2 and W <= set(U): cross.add(W)
    assert not (cross & T)
    allowed = [frozenset(Q) for Q in combinations(U, 2) if frozenset(Q) not in cross and frozenset(Q) not in T]
    rows = [sorted((A | B) & set(U)) for A, B in P]
    def test(sup):
        G = [[0] * len(U) for _ in U]
        for Q in sup:
            u, v = sorted(Q); w = rnd(); G[ix[u]][ix[v]] = G[ix[v]][ix[u]] = w
        r = rank(G)
        bad = [t for t, R in enumerate(rows) if rank([G[ix[y]] for y in R]) < r]
        return r, bad
    r0, b0 = test(list(T))
    if not b0: return dict(ok=True, how="T-only", rank=r0, U=len(U), ncross=len(cross), nallowed=len(allowed))
    for t in range(tries):
        p = rng.choice([0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 1.0])
        sup = list(T) + [Q for Q in allowed if rng.random() < p]
        r, bad = test(sup)
        if not bad: return dict(ok=True, how=f"random p={p}", rank=r, U=len(U), ncross=len(cross), nallowed=len(allowed))
    return dict(ok=False, rankT=r0, nbadT=len(b0), U=len(U), ncross=len(cross), nallowed=len(allowed))

if __name__ == "__main__":
    for fn in sys.argv[1:]:
        d = json.load(open(fn)); a, b = d["a"], d["b"]
        fams = d["families"] if "families" in d else [dict(family=d["family"])]
        for t, ent in enumerate(fams):
            fam = ent["family"]; assert check(fam, a, b)[0]
            res = analyse(fam, a, b, seed=t); res.update(file=fn.split("/")[-1], idx=t, m=len(fam),
                  used=len(set().union(*[set(A) | set(B) for A, B in fam])))
            print(json.dumps(res), flush=True)
