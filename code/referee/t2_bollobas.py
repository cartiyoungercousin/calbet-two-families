"""Referee: (i) uniqueness of equality in Bollobas (s,t) uniform theorem, via SAT on N = s+t+1, s+t+2 points;
(ii) Theorem 4 at (4,4): no valid family of size 15 on N = 7 points (SAT, ternary condition encoded with aux vars)."""
import sys, json, time
from itertools import combinations
from math import comb
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool

def bollobas_nonunique(s, t, N, timeout=60):
    pool = IDPool()
    items = []
    for S in combinations(range(N), s):
        rest = [x for x in range(N) if x not in S]
        for B in combinations(rest, t):
            items.append((frozenset(S), frozenset(B)))
    var = {it: pool.id(("x", it)) for it in items}
    cls = []
    for i, (S, B) in enumerate(items):
        for (S2, B2) in items[i + 1:]:
            if not (S & B2) or not (S2 & B):
                cls.append([-var[(S, B)], -var[(S2, B2)]])
    target = comb(s + t, s)
    card = CardEnc.atleast(lits=list(var.values()), bound=target, vpool=pool, encoding=EncType.seqcounter)
    cls += card.clauses
    # not contained in any single (s+t)-subset
    for W in combinations(range(N), s + t):
        W = frozenset(W)
        cls.append([var[it] for it in items if not (it[0] | it[1]) <= W])
    with Cadical153(bootstrap_with=cls) as sv:
        t0 = time.time()
        r = sv.solve()
        return {"s": s, "t": t, "N": N, "items": len(items), "target": target,
                "nonunique_solution_exists": r, "sec": round(time.time() - t0, 2)}

def conj_sat(a, b, N, target):
    pool = IDPool()
    items = []
    for Y in combinations(range(N), a + b - 2):
        for T in combinations(Y, 2):
            rest = [x for x in Y if x not in T]
            for S in combinations(rest, a - 2):
                C = [x for x in rest if x not in S]
                items.append((frozenset(T) | frozenset(S), frozenset(T) | frozenset(C)))
    x = {it: pool.id(("x", it)) for it in items}
    tP = {P: pool.id(("t", P)) for P in map(frozenset, combinations(range(N), 2))}
    uv = {v: pool.id(("u", v)) for v in range(N)}
    cls = []
    for it in items:
        T = it[0] & it[1]
        cls.append([-x[it], tP[T]])
        for v in T:
            cls.append([-x[it], uv[v]])
    for i, I1 in enumerate(items):
        for j, I2 in enumerate(items):
            if i == j:
                continue
            X = I1[0] & I2[1]
            if len(X) == 0:
                if i < j:
                    cls.append([-x[I1], -x[I2]])
            elif len(X) == 1:
                (v,) = X
                cls.append([-x[I1], -x[I2], -uv[v]])
            elif len(X) == 2:
                cls.append([-x[I1], -x[I2], -tP[X]])
    card = CardEnc.atleast(lits=list(x.values()), bound=target, vpool=pool, encoding=EncType.seqcounter)
    cls += card.clauses
    with Cadical153(bootstrap_with=cls) as sv:
        t0 = time.time()
        r = sv.solve()
        sol = None
        if r:
            md = set(l for l in sv.get_model() if l > 0)
            sol = [(sorted(A), sorted(B)) for it, v in x.items() if v in md for A, B in [it]]
        return {"a": a, "b": b, "N": N, "items": len(items), "target": target, "sat": r,
                "sec": round(time.time() - t0, 2), "solution": sol}

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "boll":
        s, t, N = map(int, sys.argv[2:5])
        print(json.dumps(bollobas_nonunique(s, t, N)))
    else:
        a, b, N, target = map(int, sys.argv[2:6])
        r = conj_sat(a, b, N, target)
        if r["solution"]:
            sys.path.insert(0, ".")
            import rfam
            F = rfam.Fam([(rfam.bits(A), rfam.bits(B)) for A, B in r["solution"]])
            r["recheck_valid"] = rfam.is_valid(F)
            r["recheck_shape"] = rfam.shape_ok(F, a, b)
            r["size"] = F.m
        print(json.dumps(r))
