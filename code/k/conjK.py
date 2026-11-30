"""Exact search for counterexamples to Conjecture K (|Pi_P| = 1) at fixed (a,b).

P = {0,1}, x = 0, x' = 1, Pi = {p}.  det M_0(x) = prod beta_T * S^x with S^x linear in a'.
At beta = 1 (a specialisation; generic failure implies beta=1 failure):
   S^x = sum_w a'_w (1 + N^x(w))  over GF(2),
N^x(w) = # x-excursions p -> ... -> p with x-label w:
   p ->al_j-> p (x-label = (A_j ∩ B_p) - x),  p ->be_l-> p (x-label = (A_p ∩ B_l) - x),
   p ->al_j->be_l-> p (x-label = (A_j ∩ B_l) - x), all three/two arcs with |A ∩ B| = 2.
Under x' the same with x <-> x' (al and be swap roles).
Both orientations fail  =>  N^x(w) and N^x'(w) odd for every w in K = X - P.
o-items never enter M_0 and deleting items keeps strong validity, so a counterexample may be taken
to consist of p and alpha/beta items only.  p runs over orbit representatives under the stabiliser
of (P, x) in Aut(PM).
usage: conjK.py a b time workers [solver=cpsat|sat]"""
import sys, json, time
from itertools import permutations, product
from pmlib import items, conflicts, pm, bad

a, b, tl, W = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
OPT = dict(e.split('=') for e in sys.argv[5:] if '=' in e)
solver = OPT.get('solver', 'cpsat')
ONLY = OPT.get('only')
GEN = OPT.get('beta', '1') == 'gen'   # gen: exact generic-beta failure (Laurent monomial parities)   # sanity mode: require failure of one orientation only ('0' = x)
N = a + b - 1; PMs = set(pm(N)); x, xp = 0, 1
allit = items(a, b)
Pi = [t for t in allit if t[2] == 0]
al = [t for t in allit if x in t[0] and x not in t[1] and xp in t[1] and xp not in t[0]]
be = [t for t in allit if x in t[1] and x not in t[0] and xp in t[0] and xp not in t[1]]


def stab_perms():
    """permutations of X fixing 0 and 1 and preserving the PM"""
    pairs = list(range(1, N // 2))
    for perm in permutations(pairs):
        for flips in product([0, 1], repeat=len(pairs)):
            g = {0: 0, 1: 1}
            for k, (q, f) in enumerate(zip(perm, flips)):
                src = pairs[k]
                g[2 * src] = 2 * q + f; g[2 * src + 1] = 2 * q + 1 - f
            yield g


G = list(stab_perms())
seen = set(); reps = []
for A, B, t, r in Pi:
    key = (frozenset(A), frozenset(B))
    if key in seen: continue
    orb = {(frozenset(g[u] for u in A), frozenset(g[u] for u in B)) for g in G}
    seen |= orb; reps.append((A, B, t, r))
print("Pi orbit reps", len(reps), "group", len(G), flush=True)


def W2(i, j):
    w = i[0] & j[1]
    return w if len(w) == 2 else None


def ok(i, j):
    return not bad(i[0], j[1], PMs) and not bad(j[0], i[1], PMs)


summary = []
for rep in reps:
    p = rep
    A_ = [t for t in al if ok(p, t)]; B_ = [t for t in be if ok(p, t)]
    I = A_ + B_; n = len(I); isal = [k < len(A_) for k in range(n)]
    K = [w for w in range(N) if w not in (x, xp)]
    Q = lambda u: frozenset((u, u ^ 1))
    def mono(nums, dens):
        c = {}
        for q in nums: c[q] = c.get(q, 0) + 1
        for q in dens: c[q] = c.get(q, 0) - 1
        return frozenset((q, e) for q, e in c.items() if e) if GEN else frozenset()
    terms = {}
    def add(o, w, mu, tm):
        terms.setdefault((o, w, mu), []).append(tm)
    for o in (0, 1):
        for w in K: terms.setdefault((o, w, frozenset()), [])
    T = lambda t: t[0] & t[1]
    for k in range(n):
        t = I[k]
        if W2(p, t) and W2(t, p):
            if isal[k]:
                (u,) = W2(p, t) - {xp}; (v,) = W2(t, p) - {x}
                add(0, v, mono([Q(u)], [T(t)]), (k,)); add(1, u, mono([Q(v)], [T(t)]), (k,))
            else:
                (u,) = W2(p, t) - {x}; (v,) = W2(t, p) - {xp}
                add(0, u, mono([Q(v)], [T(t)]), (k,)); add(1, v, mono([Q(u)], [T(t)]), (k,))
    for j in range(len(A_)):
        for l in range(len(A_), n):
            tj, tl_ = I[j], I[l]
            if not ok(tj, tl_): continue
            if W2(p, tj) and W2(tj, tl_) and W2(tl_, p):
                (u,) = W2(p, tj) - {xp}; (w,) = W2(tj, tl_) - {x}; (v,) = W2(tl_, p) - {xp}
                add(0, w, mono([Q(u), Q(v)], [T(tj), T(tl_)]), (j, l))
            if W2(p, tl_) and W2(tl_, tj) and W2(tj, p):
                (u,) = W2(p, tl_) - {x}; (w,) = W2(tl_, tj) - {xp}; (v,) = W2(tj, p) - {x}
                add(1, w, mono([Q(u), Q(v)], [T(tl_), T(tj)]), (l, j))
    if OPT.get('keep'):
        rp_, = set(range(N)) - p[0] - p[1]
        cls_ = {'r': {rp_}, 'R': {rp_ ^ 1}, 'S': set(p[0] - p[1]) - {rp_ ^ 1}, 'C': set(p[1] - p[0]) - {rp_ ^ 1}}
        sel = set().union(*[cls_[ch] for ch in OPT['keep']])
        ors = OPT.get('ors', '01')
        terms = {k_: v_ for k_, v_ in terms.items() if str(k_[0]) in ors}
        terms = {k_: v_ for k_, v_ in terms.items() if k_[1] in sel}
    if ONLY is not None:
        terms = {k_: v_ for k_, v_ in terms.items() if k_[0] == int(ONLY)}
    conf = [(i, j) for i in range(n) for j in range(i + 1, n) if not ok(I[i], I[j])]
    t0 = time.time()
    if solver == 'cpsat':
        from ortools.sat.python import cp_model
        md = cp_model.CpModel(); v = [md.NewBoolVar("") for _ in range(n)]
        for i, j in conf: md.AddBoolOr([v[i].Not(), v[j].Not()])
        prod_ = {}
        def lit(tm):
            if len(tm) == 1: return v[tm[0]]
            key = tuple(sorted(tm))
            if key not in prod_:
                z = md.NewBoolVar(""); i, j = key
                md.AddImplication(z, v[i]); md.AddImplication(z, v[j]); md.AddBoolOr([z, v[i].Not(), v[j].Not()])
                prod_[key] = z
            return prod_[key]
        for key, tms in terms.items():
            tgt = len(key[2]) == 0          # constant monomial: odd count cancels sigma's 1; others even
            ls = [lit(tm) for tm in tms]
            if tgt: md.AddBoolXOr(ls if ls else [md.NewConstant(0)])
            elif ls: md.AddBoolXOr(ls + [md.NewConstant(1)])
        s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = W
        st = s.Solve(md); status = s.StatusName(st)
        sol = [k for k in range(n) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) and s.Value(v[k])]
    else:
        from pysat.solvers import Cadical153
        from pysat.formula import IDPool
        pool = IDPool(); cl = []
        v = [pool.id(("v", k)) for k in range(n)]
        for i, j in conf: cl.append([-v[i], -v[j]])
        def lit(tm):
            if len(tm) == 1: return v[tm[0]]
            i, j = sorted(tm); z = pool.id(("z", i, j))
            cl.extend([[-z, v[i]], [-z, v[j]], [z, -v[i], -v[j]]]); return z
        for key, tms in terms.items():
            ls = [lit(tm) for tm in tms]
            tgt = len(key[2]) == 0
            if not ls:
                if tgt: cl.append([])
                continue
            acc = ls[0]                       # Tseitin chain for XOR, final parity must be 1
            for l2 in ls[1:]:
                y = pool.id(("x", key, len(cl)))
                cl.extend([[-y, acc, l2], [-y, -acc, -l2], [y, -acc, l2], [y, acc, -l2]]); acc = y
            cl.append([acc] if tgt else [-acc])
        with Cadical153(bootstrap_with=[c for c in cl if c]) as S:
            if any(not c for c in cl): status = "INFEASIBLE(empty)"; sol = []
            else:
                r = S.solve(); status = "FEASIBLE" if r else "INFEASIBLE"
                sol = [k for k in range(n) if r and S.get_model()[v[k] - 1] > 0]
    rec = dict(p=[sorted(p[0]), sorted(p[1])], n_items=n, empty_terms=sum(1 for k_, t in terms.items() if not t and not k_[2]),
               status=status, time=round(time.time() - t0, 1),
               sol=[[sorted(I[k][0]), sorted(I[k][1])] for k in sol])
    summary.append(rec); print(json.dumps({k: v_ for k, v_ in rec.items() if k != 'sol'}), flush=True)
json.dump(summary, open(f"logs/conjK_{a}_{b}_{solver}{'_keep' + OPT['keep'] if OPT.get('keep') else ''}{'_only' + ONLY if ONLY else ''}{'_gen' if GEN else ''}.json", "w"))
print("ALL", a, b, solver, [r["status"] for r in summary])
