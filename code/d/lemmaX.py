"""Lemma X' (free test sets) coverage.  Fix an n-set K containing U.  For each item i choose ANY
b-set Bh_i (subset of the ground set) with A_i & Bh_i = T_i.  Arc k -> i (k != i) iff
W = A_k & Bh_i has |W| <= 2 and (W is in the down-set of calT, or W is not inside K).
If some choice makes this digraph acyclic, the matrix <iota_Lambda phi(A_k), phi(Bh_i)> is
triangular with nonzero diagonal, so the rows iota_Lambda phi(A_k) are independent and |I| <= f.
Also the A-side version (choose Ah_i with Ah_i & B_i = T_i; arc i -> k iff Ah_i & B_k bad).
In-arcs of i depend only on Bh_i, so greedy peeling decides existence exactly."""
import json, sys
from itertools import combinations
from common import *
from exchange import downset_bad


def badW(W, K, Ts, U):
    if pc(W) > 2: return False
    return downset_bad(W, Ts, U) or (W & ~K) != 0


def peel(m, opts, inarcs):
    placed = set(); progress = True
    while progress and len(placed) < m:
        progress = False
        for i in range(m):
            if i in placed: continue
            if any(inn <= placed for inn in inarcs[i]):
                placed.add(i); progress = True
    return len(placed) == m


def certX(items, K, X, a, b, Ts, U, side):
    m = len(items); inarcs = []
    for i in range(m):
        A_i, B_i = items[i]; T = A_i & B_i
        sets = []
        if side == "B":
            for C in combinations(elems(X & ~A_i), b - 2):
                Bh = T | bits(C)
                sets.append(frozenset(k for k in range(m) if k != i and badW(items[k][0] & Bh, K, Ts, U)))
        else:
            for S in combinations(elems(X & ~B_i), a - 2):
                Ah = T | bits(S)
                sets.append(frozenset(k for k in range(m) if k != i and badW(Ah & items[k][1], K, Ts, U)))
        # keep minimal sets only
        sets = sorted(set(sets), key=len)
        mins = []
        for s in sets:
            if not any(t <= s for t in mins): mins.append(s)
        inarcs.append(mins)
    return peel(m, None, inarcs)


def run(fams, out):
    res = []
    for name, a, b, items in fams:
        n = a + b - 2; fam = Fam(items); X = fam.X(); U = fam.U(); Ts = fam.Tset()
        if pc(X) == n or pc(U) > n: continue
        okB = okA = nK = 0
        for add in combinations(elems(X & ~U), n - pc(U)):
            K = U | bits(add); nK += 1
            okB += certX(items, K, X, a, b, Ts, U, "B")
            okA += certX(items, K, X, a, b, Ts, U, "A")
        res.append(dict(name=name, m=len(items), X=pc(X), U=pc(U), n=n, nK=nK, okB=okB, okA=okA))
    with open(out, "w") as fo:
        for r in res: fo.write(json.dumps(r) + "\n")
    tot = len(res); cov = sum(1 for r in res if r["okA"] + r["okB"])
    print("families", tot, "certified by Lemma X' (some K>=U, A or B side):", cov)
    print("all K>=U certified (B side):", sum(r["okB"] == r["nK"] for r in res))
    for r in res:
        if not (r["okA"] + r["okB"]): print(r)


if __name__ == "__main__":
    run(load_all(), "logs/lemmaX_stored.jsonl")
