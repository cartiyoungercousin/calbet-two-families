"""A-only coordinate fold criterion (agent E, Proposition E1 in CALBET_E.md).
Find pi: X -> [n], injective on every A_i, such that the 'bad' relation
   bad(i,j)  <=>  i != j and pi(A_i) = pi(S_j) u pi(T_k) for some k
is empty (symmetric version) -- or, with --skew, acyclic (CEGAR on cycles).
Then c_i = iota_F e_{pi A_i}, F = sum_{P in pi(T)} e_P^*, has a triangular nonzero minor against
the test covectors e^*_{pi S_j}, so |I| <= rank iota_F <= g(n,a-2) = f.
Usage: py foldA.py SET [limit] [--skew] [--timeout s]"""
import sys, json, time
from itertools import combinations
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from ecommon import *


def build(items, a, b, symmetric=True):
    n = a + b - 2
    F, X, U, Ts = info(items)
    Xl = elems(X); Tl = sorted(Ts)
    pool = IDPool(); cl = []
    p = lambda x, c: pool.id(("p", x, c))
    for x in Xl:
        lits = [p(x, c) for c in range(n)]
        cl += CardEnc.equals(lits, 1, vpool=pool, encoding=EncType.seqcounter).clauses
    for A, B in items:
        for c in range(n):
            cl += CardEnc.atmost([p(x, c) for x in elems(A)], 1, vpool=pool, encoding=EncType.pairwise).clauses
    def e(x, z):
        if x > z: x, z = z, x
        key = ("e", x, z)
        if key not in pool.obj2id:
            v = pool.id(key)
            for c in range(n):
                cl.append([-p(x, c), -p(z, c), v])
        return pool.id(key)
    def y(x, Z):  # y -> pi(x) not in pi(Z)
        key = ("y", x, Z)
        if key not in pool.obj2id:
            v = pool.id(key)
            for z in elems(Z):
                cl.append([-v, -e(x, z)])
        return pool.id(key)
    badlit = {}
    m = len(items)
    for i in range(m):
        Ai = items[i][0]
        for j in range(m):
            if i == j: continue
            Sj = items[j][0] & ~items[j][1]
            for Tk in Tl:
                Z = Sj | Tk
                if pc(Z) != a: continue  # T_k meets S_j: pi(S_j) u pi(T_k) has < a points unless folded; handled below
                free = [x for x in elems(Ai & ~Z)]
                if not free:      # A_i = S_j u T_k literally: impossible for valid families
                    raise ValueError("A_i = S_j u T_k")
                if symmetric:
                    cl.append([y(x, Z) for x in free])
                else:
                    bv = pool.id(("bad", i, j))
                    cl.append([bv] + [y(x, Z) for x in free])
                    badlit[(i, j)] = bv
    return pool, cl, badlit, Xl, n


def solve(items, a, b, symmetric=True, timeout=60):
    pool, cl, badlit, Xl, n = build(items, a, b, symmetric)
    s = Cadical153(bootstrap_with=cl)
    t0 = time.time(); rounds = 0
    while True:
        rounds += 1
        ok = s.solve()
        if not ok:
            return dict(ok=False, rounds=rounds, sec=round(time.time() - t0, 2))
        model = set(l for l in s.get_model() if l > 0)
        pi = {x: next(c for c in range(n) if pool.id(("p", x, c)) in model) for x in Xl}
        if symmetric:
            return dict(ok=True, pi=pi, rounds=rounds, sec=round(time.time() - t0, 2))
        # recompute the true bad relation from pi and look for a cycle
        bad = true_bad(items, pi)
        cyc = find_cycle(len(items), bad)
        if cyc is None:
            return dict(ok=True, pi=pi, bad=len(bad), rounds=rounds, sec=round(time.time() - t0, 2))
        s.add_clause([-badlit[e] for e in cyc if e in badlit])
        if time.time() - t0 > timeout:
            return dict(ok=None, rounds=rounds, sec=round(time.time() - t0, 2))


def true_bad(items, pi):
    img = lambda S: frozenset(pi[x] for x in elems(S))
    Ts = {img(A & B) for A, B in items}
    bad = set()
    for i, (Ai, Bi) in enumerate(items):
        IA = img(Ai)
        for j, (Aj, Bj) in enumerate(items):
            if i == j: continue
            ISj = img(Aj & ~Bj)
            if ISj <= IA and (IA - ISj) in Ts:
                bad.add((i, j))
    return bad


def find_cycle(m, arcs):
    adj = {}
    for i, j in arcs: adj.setdefault(i, []).append(j)
    color = [0] * m; stack = []
    def dfs(u):
        color[u] = 1; stack.append(u)
        for v in adj.get(u, []):
            if color[v] == 1:
                k = stack.index(v); cyc = stack[k:] + [v]
                return [(cyc[t], cyc[t + 1]) for t in range(len(cyc) - 1)]
            if color[v] == 0:
                r = dfs(v)
                if r: return r
        color[u] = 2; stack.pop(); return None
    sys.setrecursionlimit(10000)
    for u in range(m):
        if color[u] == 0:
            r = dfs(u)
            if r: return r
    return None


def verify(items, a, b, pi):
    """independent end-to-end check over GF(2^16): c_i = iota_F e_{pi A_i} and the minor against e*_{pi S_j}."""
    import rgf, random
    n = a + b - 2; rng = random.Random(1)
    for A, B in items:
        assert len({pi[x] for x in elems(A)}) == a
    img = lambda S: frozenset(pi[x] for x in elems(S))
    Ts = sorted({tuple(sorted(img(A & B))) for A, B in items})
    lam = {P: rgf.rnd(rng) or 1 for P in Ts}
    rows = []
    cols = [img(A & ~B) for A, B in items]
    for A, B in items:
        IA = img(A); c = {}
        for P in Ts:
            if set(P) <= IA:
                c[IA - set(P)] = c.get(IA - set(P), 0) ^ lam[P]
        rows.append([c.get(S, 0) for S in cols])
    return rgf.rank(rows) == len(items)


if __name__ == "__main__":
    args = sys.argv[1:]
    skew = "--skew" in args; args = [x for x in args if x != "--skew"]
    which = args[0]; limit = int(args[1]) if len(args) > 1 else None
    fams = load(which, limit)
    tot = ok = 0; res = []
    for name, a, b, items in fams:
        F, X, U, Ts = info(items)
        if pc(X) == a + b - 2: continue
        r = solve(items, a, b, symmetric=not skew)
        tot += 1
        if r["ok"]:
            assert verify(items, a, b, r["pi"]), name
            ok += 1
        res.append(dict(name=name, a=a, b=b, m=len(items), X=pc(X), U=pc(U), ok=r["ok"], sec=r["sec"]))
    print(json.dumps(dict(set=which, skew=skew, nonrestricted=tot, fold_ok=ok)))
    for r in res:
        if not r["ok"]: print(r)
