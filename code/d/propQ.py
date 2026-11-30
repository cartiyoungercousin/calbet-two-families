"""Proposition Q test (|X| = n+1, U = X, K = X - x).  I_x = {i : x in T_i}, T_i = {x, v_i}.
Cross points: w_ij (A_i & B_j = {x, w_ij}, i != j in I_x).  For Z a set of points of K whose
T_K-edges are all specialised to lambda = 0: the I_x-block entry (i,j) = q_w p_r survives only if
w_ij not in Z, and the diagonal survives iff v_i has a T_K-neighbour outside Z (and v_i not in Z).
Certificate: some x and Z with all diagonals surviving and surviving off-diagonal pattern acyclic.
Reports coverage with Z = all cross points, and with the best Z (search over subsets)."""
import json, sys, glob
from itertools import combinations
from common import *
from supU_survey import comps


def analyse(items, X):
    Ts = {A & B for A, B in items}
    nb = {}
    for P in Ts:
        u, v = elems(P); nb.setdefault(u, set()).add(v); nb.setdefault(v, set()).add(u)
    best = (False, False)
    for x in elems(X):
        I = [i for i, (A, B) in enumerate(items) if (A & B) >> x & 1]
        vs = {i: elems((items[i][0] & items[i][1]) & ~(1 << x))[0] for i in I}
        arcs = {}
        for i in I:
            for j in I:
                if i == j: continue
                W = items[i][0] & items[j][1]
                if pc(W) == 2:
                    arcs[(i, j)] = elems(W & ~(1 << x))[0]
        Wst = sorted(set(arcs.values()))
        def ok(Z):
            for i in I:
                if vs[i] in Z or not any(r != x and r not in Z for r in nb[vs[i]]): return False
            pos = {i: t for t, i in enumerate(I)}
            ar = [(pos[i], pos[j]) for (i, j), w in arcs.items() if w not in Z]
            return not comps(len(I), ar)
        full = ok(set(Wst))
        anyZ = full or any(ok(set(Z)) for k in range(len(Wst)) for Z in combinations(Wst, k))
        best = (best[0] or full, best[1] or anyZ)
        if best[1] and best[0]: break
    return best


if __name__ == "__main__":
    from collections import Counter
    for f in sys.argv[1:]:
        c = Counter()
        for l in open(f):
            r = json.loads(l)
            items = [(bits(A), bits(B)) for A, B in r["family"]]
            c[analyse(items, Fam(items).X())] += 1
        print(f, dict(c))
