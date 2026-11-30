"""Two-sided exchange search for the families where one-sided exchange fails.
State: a valid family with fixed T's; move: replace one B_j (B~_j & A_j = T_j) or one A_i
(A~_i & B_i = T_i) keeping validity (checked by the referee's literal checker).  Objective: min over
n-sets K with O' condition (a) of the number of vertices on cycles of D_K.  0 = Theorem O' applies."""
import json, sys, random
from itertools import combinations
from common import *
from exchange import downset_bad, cond_a, arc
from supU_survey import comps


def score(items, X, n):
    best = 10 ** 9
    for Kt in combinations(elems(X), n):
        K = bits(Kt)
        if not cond_a(items, K): continue
        arcs = [(i, j) for i in range(len(items)) for j in range(len(items)) if i != j and arc(items[i][0], items[j][1], K)]
        best = min(best, sum(len(c) for c in comps(len(items), arcs)))
    return best


def moves(items, X, a, b, Ts, U):
    m = len(items)
    for j in range(m):
        A_j, B_j = items[j]; T = A_j & B_j
        for C in combinations(elems(X & ~A_j), b - 2):
            B = T | bits(C)
            if B != B_j and all(not downset_bad(items[i][0] & B, Ts, U) for i in range(m) if i != j):
                yield j, (A_j, B)
        for S in combinations(elems(X & ~B_j), a - 2):
            A = T | bits(S)
            if A != A_j and all(not downset_bad(A & items[k][1], Ts, U) for k in range(m) if k != j):
                yield j, (A, B_j)


if __name__ == "__main__":
    targets = sys.argv[1:]
    fams = {f[0]: f for f in load_all()}
    for key in targets:
        name, a, b, items = fams[key]; n = a + b - 2
        fam = Fam(items); X0 = fam.X(); Ts = fam.Tset(); U = fam.U()
        rng = random.Random(1)
        found = None
        for restart in range(30):
            cur = list(items); sc = score(cur, X0, n)
            for step in range(60):
                if sc == 0: break
                mv = list(moves(cur, X0, a, b, Ts, U))
                rng.shuffle(mv)
                improved = False
                for j, it in mv[:200]:
                    new = list(cur); new[j] = it
                    s2 = score(new, Fam(new).X() | X0, n)
                    if s2 < sc or (s2 == sc and rng.random() < 0.3):
                        cur, sc, improved = new, s2, True
                        break
                if not improved: break
            if sc == 0:
                assert rfam.valid(Fam(cur)) and {A & B for A, B in cur} == Ts
                found = cur; break
        print(json.dumps(dict(name=name, certified=found is not None,
                              family=[[elems(A), elems(B)] for A, B in found] if found else None)), flush=True)
