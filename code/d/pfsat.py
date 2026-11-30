"""SAT search for a family that robustly fails Prop. 4 (the triangular symplectic criterion).

Ground set X = [n+1] (n+1 even), calT = the fixed perfect matching {01, 23, ...}, U = X.
Variables x_item for all items (A,B) with A & B in calT.  Constraints:
  - validity: for chosen i != j, A_i & B_j is not empty, not a singleton (U = X), not a T-pair;
  - every T-pair is used (so U = X);
  - Pfaffian obstruction: for every perfect matching mu != calT of X, some two chosen items i, j
    have both cross labels A_i & B_j and A_j & B_i in mu (a directed cycle of mu-labelled arcs);
  - optional: at least L items.
If SAT, the family fails Prop. 4 for EVERY order, d, omega, phibar (rank G <= n < |X| forces
Pf G = 0, but every perfect matching except calT contains an edge of a backward arc, so
Pf G = prod_T G_T != 0).  Usage: py pfsat.py a b [min_items] [seconds]"""
import sys, json, time
from itertools import combinations
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from common import *
from pfobs import perfect_matchings


def main():
    a, b = int(sys.argv[1]), int(sys.argv[2])
    L = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    n = a + b - 2; N = n + 1; assert N % 2 == 0
    PM = [bits((2 * t, 2 * t + 1)) for t in range(N // 2)]
    Ts = set(PM)
    items = []
    for T in PM:
        rest = [x for x in range(N) if not (T >> x) & 1]
        for S in combinations(rest, a - 2):
            r2 = [x for x in rest if x not in S]
            for C in combinations(r2, b - 2):
                items.append((T | bits(S), T | bits(C)))
    pool = IDPool(); x = [pool.id(("x", i)) for i in range(len(items))]
    cl = []
    def bad(W):
        return pc(W) <= 1 or W in Ts
    for i, j in combinations(range(len(items)), 2):
        if bad(items[i][0] & items[j][1]) or bad(items[j][0] & items[i][1]):
            cl.append([-x[i], -x[j]])
    for T in PM:
        cl.append([x[i] for i, it in enumerate(items) if it[0] & it[1] == T])
    allp = set(frozenset((u, v)) for u in range(N) for v in range(u + 1, N))
    mus = [set(bits(e) for e in mu) for mu in perfect_matchings(list(range(N)), allp)]
    mus = [mu for mu in mus if mu != Ts]
    # compatible pairs only (incompatible pairs can never both be chosen)
    incompatible = set((c[0], c[1]) for c in cl if len(c) == 2)
    # general cycle encoding: for each mu, a nonempty set C_mu of chosen items in which every
    # item has an arc (A_i & B_j in mu) to another item of C_mu  =>  a directed cycle of mu-arcs.
    out = {}
    for i in range(len(items)):
        for j in range(len(items)):
            if i == j: continue
            p = (min(i, j), max(i, j))
            if (-x[p[0]], -x[p[1]]) in incompatible: continue
            W = items[i][0] & items[j][1]
            if pc(W) == 2: out.setdefault(W, []).append((i, j))
    for t, mu in enumerate(mus):
        succ = {}
        for e in mu:
            for i, j in out.get(e, []):
                succ.setdefault(i, []).append(j)
        z = {i: pool.id(("z", t, i)) for i in succ}
        cl.append(list(z.values()))
        for i, js in succ.items():
            cl.append([-z[i], x[i]])
            cl.append([-z[i]] + [z[j] for j in js if j in z])
    if L > 1:
        enc = CardEnc.atleast(lits=x, bound=L, vpool=pool, encoding=EncType.seqcounter)
        cl += enc.clauses
    t0 = time.time()
    with Cadical153(bootstrap_with=cl) as s:
        ok = s.solve()
        res = dict(a=a, b=b, N=N, items=len(items), perfect_matchings_other=len(mus), min_items=L,
                   sat=ok, sec=round(time.time() - t0, 1))
        if ok:
            model = set(v for v in s.get_model() if v > 0)
            fam = [items[i] for i in range(len(items)) if x[i] in model]
            F = Fam(fam)
            assert rfam.valid(F) and rfam.shape_ok(F, a, b) and pc(F.U()) == N
            res["m"] = len(fam)
            res["family"] = [[elems(A), elems(B)] for A, B in fam]
    print(json.dumps(res))


main()
