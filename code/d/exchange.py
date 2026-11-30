"""Exchange test.  For a valid family (A_i,B_i) and an n-set K, a B-exchange replaces each B_j by any
b-set B~_j with B~_j & A_j = T_j and A_i & B~_j outside the down-set of calT for all i != j.  The
new family is valid with the same A's and T's and the same size, so the conjecture for it implies
the conjecture for the original.  Constraints for different j are independent, so 'some B-exchange
has an acyclic K-digraph' is decided by greedy peeling.  Same for A-exchanges (A~_i & B_i = T_i).
Reports, per family: whether some K (satisfying O' condition (a)) admits an acyclic B- or
A-exchange."""
import json, sys
from itertools import combinations
from common import *


def downset_bad(W, Ts, U):
    if W == 0: return True
    if W & (W - 1) == 0: return bool(W & U)
    return W in Ts


def options_B(items, j, X, b, Ts, U):
    A_j, B_j = items[j]
    T = A_j & B_j
    pool = elems(X & ~A_j)
    out = []
    for C in combinations(pool, b - 2):
        B = T | bits(C)
        if all(downset_bad(items[i][0] & B, Ts, U) is False for i in range(len(items)) if i != j):
            out.append(B)
    return out


def options_A(items, i, X, a, Ts, U):
    A_i, B_i = items[i]
    T = A_i & B_i
    pool = elems(X & ~B_i)
    out = []
    for S in combinations(pool, a - 2):
        A = T | bits(S)
        if all(downset_bad(A & items[j][1], Ts, U) is False for j in range(len(items)) if j != i):
            out.append(A)
    return out


def arc(A, B, K):
    W = A & B
    return pc(W) <= 2 and (W & ~K) != 0


def peel_B(items, opts, K):
    m = len(items); placed = set(); choice = {}
    progress = True
    while progress and len(placed) < m:
        progress = False
        for j in range(m):
            if j in placed: continue
            for B in opts[j]:
                if all(i in placed for i in range(m) if i != j and arc(items[i][0], B, K)):
                    placed.add(j); choice[j] = B; progress = True; break
    return len(placed) == m, choice


def peel_A(items, opts, K):
    # A-exchange: choose A~_i; arcs i->j depend on A~_i.  Peel sinks from the end.
    m = len(items); placed = set(); choice = {}
    progress = True
    while progress and len(placed) < m:
        progress = False
        for i in range(m):
            if i in placed: continue
            for A in opts[i]:
                if all(j in placed for j in range(m) if j != i and arc(A, items[j][1], K)):
                    placed.add(i); choice[i] = A; progress = True; break
    return len(placed) == m, choice


def cond_a(items, K):
    Ts = {A & B for A, B in items}
    TK = [t for t in Ts if t & ~K == 0]
    UK = 0
    for t in TK: UK |= t
    for A, B in items:
        T = A & B
        if T & ~K == 0: continue
        inter = T & K
        if inter == 0:
            if not TK: return False
        elif not (inter & UK): return False
    return True


if __name__ == "__main__":
    res = []
    for name, a, b, items in load_all():
        n = a + b - 2; fam = Fam(items); X = fam.X(); U = fam.U()
        if pc(X) == n: continue
        Ts = fam.Tset()
        oB = [options_B(items, j, X, b, Ts, U) for j in range(len(items))]
        oA = [options_A(items, i, X, a, Ts, U) for i in range(len(items))]
        okB = okA = 0; Ks = 0; okB_supU = okA_supU = nsup = 0
        for Kt in combinations(elems(X), n):
            K = bits(Kt)
            if not cond_a(items, K): continue
            Ks += 1
            rb = peel_B(items, oB, K)[0]; ra = peel_A(items, oA, K)[0]
            okB += rb; okA += ra
            if U & ~K == 0:
                nsup += 1; okB_supU += rb; okA_supU += ra
        res.append(dict(name=name, a=a, b=b, m=len(items), X=pc(X), U=pc(U), Ks=Ks, okB=okB, okA=okA,
                        nsup=nsup, okB_supU=okB_supU, okA_supU=okA_supU))
    json.dump(res, open("logs/exchange.json", "w"))
    from collections import Counter
    c = Counter()
    for r in res:
        c["some K: B or A"] += (r["okB"] + r["okA"] > 0)
        c["some K: B"] += (r["okB"] > 0)
        c["some K: A"] += (r["okA"] > 0)
        if r["U"] <= r["a"] + r["b"] - 2:
            c["|U|<=n"] += 1
            c["|U|<=n, K>=U: B or A"] += (r["okB_supU"] + r["okA_supU"] > 0)
    print(len(res), dict(c))
    for r in res:
        if r["okB"] + r["okA"] == 0: print(r)
