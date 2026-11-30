r"""Search for a 'diagonalising Gram matrix' G (Needed Lemma NL).
Given a valid family, bad pairs = 2-sets Q subset A_i, Q not in T-graph, Q contains A_i & B_j (j != i).
Want alternating G on X (char 2: symmetric, zero diagonal) with
 (1) G_Q = 0 on bad pairs, (2) G_{T_i} != 0, (3) rank G <= n and rank G[Y_i, :] = rank G for all i.
Then phi, F exist with M_ij = delta_ij * det(phi Y_i) * G_{T_i}, so |I| <= g by Lemma R.
Strategy: support = T-graph plus a random subset of non-bad pairs, random GF(2^16) weights."""
import sys, json, random
from itertools import combinations
from gf import rnd, rank
from check import check

def analyse(fam, a, b, tries=200, seed=0):
    rng = random.Random(seed); random.seed(seed)
    n = a + b - 2
    X = sorted(set().union(*[set(A) | set(B) for A, B in fam])); idx = {x: t for t, x in enumerate(X)}
    P = [(frozenset(A), frozenset(B)) for A, B in fam]
    T = {A & B for A, B in P}
    bad = set()
    for i, (Ai, Bi) in enumerate(P):
        for j, (Aj, Bj) in enumerate(P):
            if i == j: continue
            W = Ai & Bj
            if len(W) > 2: continue
            for Q in combinations(sorted(Ai), 2):
                Q = frozenset(Q)
                if Q not in T and W <= Q: bad.add(Q)
    good = [frozenset(Q) for Q in combinations(X, 2) if frozenset(Q) not in bad and frozenset(Q) not in T]
    Ys = [sorted(A | B) for A, B in P]
    def test(support):
        G = [[0] * len(X) for _ in X]
        for Q in support:
            u, v = sorted(Q); w = rnd(); G[idx[u]][idx[v]] = G[idx[v]][idx[u]] = w
        r = rank(G)
        if r > n: return r, False
        okY = all(rank([G[idx[y]] for y in Y]) == r for Y in Ys)
        return r, okY
    r0, ok0 = test(list(T))
    if ok0: return dict(m=len(P), Tonly=True, rank=r0, nbad=len(bad), ngood=len(good))
    for t in range(tries):
        p = rng.random()
        sup = list(T) + [Q for Q in good if rng.random() < p * 0.5]
        r, ok = test(sup)
        if ok: return dict(m=len(P), Tonly=False, found_at=t, rank=r, nbad=len(bad), ngood=len(good), rankTonly=r0)
    return dict(m=len(P), Tonly=False, found=False, rankTonly=r0, nbad=len(bad), ngood=len(good))

if __name__ == "__main__":
    d = json.load(open(sys.argv[1])); a, b = d["a"], d["b"]
    fams = d["families"] if "families" in d else [dict(family=d["family"])]
    for t, ent in enumerate(fams):
        fam = ent["family"]
        assert check(fam, a, b)[0]
        res = analyse(fam, a, b, seed=t); res["idx"] = t
        res["used"] = len(set().union(*[set(A) | set(B) for A, B in fam]))
        print(json.dumps(res), flush=True)
