"""J: Criterion tau (A-side / B-side coordinate test covectors with generic outside points).
Regime alpha: K is an n-set containing U, outside points O = X \\ K are non-U.
For each item j choose tau_j in K \\ A_j with |tau_j| = |S_j \\ K| and put S'_j = (S_j & K) | tau_j.
bad(i,j), i != j  <=>  some T-pair P with P & S'_j = 0 and (A_i & K) subset S'_j | P.
If bad is acyclic then the c_i are independent, so m <= f (proof in CALBET_J.md section 2).
B-side: the same with (A, S) replaced by (B, C).
Also a numerical end-to-end check: the coefficient matrix C'[i,j] = coeff of e_{S'_j} in c_i is
computed literally from c_i = iota_F phi(A_i) at a random point and must be triangular, nonzero diagonal.
Usage: functions; main runs the excess cores with |U| <= n."""
import sys, json, random, time
from itertools import combinations, product
from jlib import *


def side(items, s):
    """s = 'A' -> (A, S) ; s = 'B' -> (B, C) i.e. transposed family."""
    return items if s == "A" else [(B, A) for A, B in items]


def bad_rel(items, K, Sp, Ts):
    m = len(items); arcs = []
    for j in range(m):
        Spj = Sp[j]
        Ps = [P for P in Ts if not (P & Spj)]
        for i in range(m):
            if i == j: continue
            AiK = items[i][0] & K
            if any((AiK & ~(Spj | P)) == 0 for P in Ps):
                arcs.append((i, j))
    return arcs


def search_tau(items, K, rng, budget=2.0, Ts=None):
    """items already on the chosen side.  Returns (Sp, order) or None."""
    m = len(items)
    T = [A & B for A, B in items]
    if Ts is None: Ts = sorted(set(T))
    S = [A & ~(A & B) for A, B in items]
    opts = []
    for j, (A, B) in enumerate(items):
        k = pc(S[j] & ~K)
        free = el(K & ~A)
        if k == 0:
            opts.append([S[j] & K])
        else:
            opts.append([(S[j] & K) | bm(c) for c in combinations(free, k)])
    var = [j for j in range(m) if len(opts[j]) > 1]
    tot = 1
    for j in var: tot *= len(opts[j])
    t0 = time.time()
    def attempt(Sp):
        arcs = bad_rel(items, K, Sp, Ts)
        return R.acyclic(m, arcs)
    if tot <= 4000:
        for ch in product(*[opts[j] for j in var]):
            Sp = [opts[j][0] for j in range(m)]
            for j, c in zip(var, ch): Sp[j] = c
            o = attempt(Sp)
            if o is not None: return Sp, o
            if time.time() - t0 > budget: break
        return None
    # local search: minimise number of items on cycles
    Sp = [rng.choice(opts[j]) for j in range(m)]
    def score(Sp):
        arcs = bad_rel(items, K, Sp, Ts)
        cs = sccs(m, arcs)
        return sum(len(c) for c in cs if len(c) > 1), arcs
    sc, arcs = score(Sp)
    while time.time() - t0 < budget:
        if sc == 0:
            return Sp, R.acyclic(m, arcs)
        j = rng.choice(var); old = Sp[j]; Sp[j] = rng.choice(opts[j])
        s2, a2 = score(Sp)
        if s2 <= sc or rng.random() < 0.05:
            sc, arcs = s2, a2
        else:
            Sp[j] = old
    return None


def cvec_check(items, K, Sp, order, n, rng):
    """Literal check: c_i = iota_F phi(A_i) in Lambda^{a-2}(K^n), F on T-pairs (all inside K),
    phi = id on K, random outside.  Coefficient matrix on e_{S'_j} must be triangular in `order`
    with nonzero diagonal (hence c_i independent)."""
    Kl = el(K); pos = {u: t for t, u in enumerate(Kl)}
    X = 0
    for A, B in items: X |= A | B
    p = {x: [rnd(rng) for _ in range(n)] for x in el(X & ~K)}
    Ts = sorted(set(A & B for A, B in items))
    g = {P: rnd(rng) for P in Ts}
    a = pc(items[0][0])
    # phi(A_i) as dict {frozen coord set (bitmask over K positions): coeff}
    def wedge_phiA(A):
        cur = {bm(pos[u] for u in el(A & K)): 1}
        for x in el(A & ~K):
            nxt = {}
            for s, c in cur.items():
                for t in range(n):
                    if (s >> t) & 1: continue
                    v = smul(c, p[x][t])
                    if v: nxt[s | (1 << t)] = nxt.get(s | (1 << t), 0) ^ v
            cur = nxt
        return cur
    def iota(w):
        out = {}
        for s, c in w.items():
            for P in Ts:
                u, v = el(P); bp = (1 << pos[u]) | (1 << pos[v])
                if s & bp == bp:
                    k = s & ~bp; out[k] = out.get(k, 0) ^ smul(c, g[P])
        return out
    cs = [iota(wedge_phiA(A)) for A, B in items]
    cols = [bm(pos[u] for u in el(s)) for s in Sp]
    rk = {i: r for r, i in enumerate(order)}
    m = len(items)
    for i in range(m):
        for j in range(m):
            v = cs[i].get(cols[j], 0)
            if i == j and v == 0: return False, "zero diag %d" % i
            if i != j and v and rk[i] > rk[j]:
                return False, "backward %d->%d" % (i, j)
    return True, ""


def crit_tau(items, n, rng, budget=2.0, check=True, Ks=None):
    I = Info(items)
    if pc(I.U) > n: return None
    rest = el(I.X & ~I.U)
    if Ks is None:
        Ks = [I.U | bm(ex) for ex in combinations(rest, n - pc(I.U))]
    for K in Ks:
        for s in "AB":
            it = side(items, s)
            r = search_tau(it, K, rng, budget)
            if r is not None:
                Sp, order = r
                if check:
                    ok, why = cvec_check(it, K, Sp, order, n, rng)
                    if not ok:
                        ok, why = cvec_check(it, K, Sp, order, n, rng)  # random zero retry
                    assert ok, why
                return dict(K=el(K), side=s, Sp=[el(x) for x in Sp])
    return None


if __name__ == "__main__":
    rng = random.Random(5)
    from collections import Counter
    agg = Counter(); out = open(sys.argv[1], "w") if len(sys.argv) > 1 else None
    for name, it in load_excess():
        I = Info(it)
        if pc(I.U) > I.n: continue
        r = crit_tau(it, I.n, rng)
        agg[r is not None] += 1
        print(name, I.m, "tau:", None if r is None else (r["K"], r["side"]), flush=True)
        if out: out.write(json.dumps(dict(name=name, m=I.m, ok=r is not None, cert=r)) + "\n")
    print(dict(agg))
