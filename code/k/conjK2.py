"""Two T-pairs at once: is there a strong-valid configuration with |Pi_{P1}| = |Pi_{P2}| = 1 in which
D' fails (generic a', beta) at BOTH orientations of P1 AND of P2?   P1 = {0,1}, P2 = {2,3}.

Exact XOR system as in conjK.py (generic failure of orientation x at P with Pi = {p} <=> for every
x-label w and Laurent monomial mu in beta: #(excursions) = [mu = 1] mod 2), imposed for the four
orientations 0, 1, 2, 3.  p1 runs over the Pi_{P1}-orbits where Conjecture K fails (necessary);
p2 over the items with T = P2 compatible with p1 whose own pattern is K-failing, up to the
stabiliser of (P1, p1, P2).  Items: every item with T not in {P1,P2} compatible with p1, p2 that is
hard for P1 or for P2 (items that are o for both never enter either M_0).
usage: conjK2.py a b time workers [solver=cpsat|sat] [maxp2=..]"""
import sys, json, time
from itertools import permutations, product
from pmlib import items, pm, bad

a, b, tl, W = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
OPT = dict(e.split('=') for e in sys.argv[5:] if '=' in e)
solver = OPT.get('solver', 'cpsat')
EXTRA = OPT.get('extra0') == '1'   # allow more items with T = P1; P1 then fails via a zero S-row of p1 (no arcs into extra Pi items)
N = a + b - 1; PMs = set(pm(N)); t = N // 2
allit = items(a, b)
fz = lambda s_: frozenset(s_)
W2 = lambda i, j: (lambda w: w if len(w) == 2 else None)(i[0] & j[1])
ok = lambda i, j: not bad(i[0], j[1], PMs) and not bad(j[0], i[1], PMs)
Qf = lambda u: frozenset((u, u ^ 1))


def pm_perms(fixed_pairs):
    """PM automorphisms mapping each pair in fixed_pairs to itself (swaps allowed)"""
    free = [k for k in range(t) if k not in fixed_pairs]
    for perm in permutations(free):
        for flips in product([0, 1], repeat=t):
            g = {}
            for k in range(t):
                q = k if k in fixed_pairs else perm[free.index(k)]
                g[2 * k] = 2 * q + flips[k]; g[2 * k + 1] = 2 * q + 1 - flips[k]
            yield g


def img(g, it_):
    return (fz(g[u] for u in it_[0]), fz(g[u] for u in it_[1]))


def classify(it_, x):
    xp = x ^ 1; A, B = it_[0], it_[1]
    if A & B == fz((x, xp)): return "Pi"
    if x in A and x not in B and xp in B and xp not in A: return "al"
    if x in B and x not in A and xp in A and xp not in B: return "be"
    return "o"


def terms_for(p, I, x):
    """XOR terms for generic failure of orientation x at P = {x, x^1} with Pi = {p}; I = list of items.
    returns dict (w, mu) -> list of index tuples (into I)"""
    xp = x ^ 1
    mono = lambda nums, dens: frozenset((q, e) for q, e in
                                        {q: nums.count(q) - dens.count(q) for q in set(nums) | set(dens)}.items() if e)
    T = lambda u: u[0] & u[1]
    K = [w for w in range(N) if w not in (x, xp)]
    tm = {(w, frozenset()): [] for w in K}
    cl = [classify(u, x) for u in I]
    al = [k for k in range(len(I)) if cl[k] == "al"]; be = [k for k in range(len(I)) if cl[k] == "be"]
    for k in al + be:
        u_ = I[k]
        if W2(p, u_) and W2(u_, p):
            if cl[k] == "al":
                (uu,) = W2(p, u_) - {xp}; (vv,) = W2(u_, p) - {x}
                tm.setdefault((vv, mono([Qf(uu)], [T(u_)])), []).append((k,))
            else:
                (uu,) = W2(p, u_) - {x}; (vv,) = W2(u_, p) - {xp}
                tm.setdefault((uu, mono([Qf(vv)], [T(u_)])), []).append((k,))
    outj = [j for j in al if W2(p, I[j])]; inl = [l for l in be if W2(I[l], p)]
    for j in outj:
        for l in inl:
            if not ok(I[j], I[l]) or not W2(I[j], I[l]): continue
            (uu,) = W2(p, I[j]) - {xp}; (ww,) = W2(I[j], I[l]) - {x}; (vv,) = W2(I[l], p) - {xp}
            tm.setdefault((ww, mono([Qf(uu), Qf(vv)], [T(I[j]), T(I[l])])), []).append((j, l))
    return tm


# K-failing patterns at P1 (from conjK logs)
fails = [r for r in json.load(open(f"logs/conjK_{a}_{b}_cpsat_gen.json")) if r["status"] in ("OPTIMAL", "FEASIBLE")]
G1 = list(pm_perms([0]))
failset = set()
for r in fails:
    p = (fz(r["p"][0]), fz(r["p"][1]))
    for g in G1: failset.add(img(g, p))
swap01 = lambda it_: (fz({0: 2, 1: 3, 2: 0, 3: 1}.get(u, u) for u in it_[0]), fz({0: 2, 1: 3, 2: 0, 3: 1}.get(u, u) for u in it_[1]))
G12 = list(pm_perms([0, 1]))
results = []
if 'pick' in OPT: fails = [fails[int(OPT['pick'])]]
for r in fails:
    p1 = (fz(r["p"][0]), fz(r["p"][1]))
    stab = [g for g in G12 if img(g, p1) == p1]
    cands = [u for u in allit if u[2] == 1 and ok(p1, u) and swap01(u[:2]) in failset]
    reps = []; seen = set()
    for u in cands:
        key = (u[0], u[1])
        if key in seen: continue
        seen |= {img(g, key) for g in stab}; reps.append(key)
    reps = reps[:int(OPT.get('maxp2', 10 ** 9))]
    print("p1", [sorted(p1[0]), sorted(p1[1])], "p2 candidates", len(cands), "orbit reps", len(reps), flush=True)
    for p2 in reps:
        I = [(u[0], u[1]) for u in allit if u[2] not in (0, 1) and ok(p1, u) and ok(p2, u)
             and (classify(u, 0) != "o" or classify(u, 2) != "o")]
        ex = [(u[0], u[1]) for u in allit if u[2] == 0 and (u[0], u[1]) != p1 and ok(p1, u) and ok(p2, u)] if EXTRA else []
        I = [p1, p2] + I + ex    # indices 0, 1 forced in
        n = len(I); exs = set(range(n - len(ex), n))
        hard0 = [k for k in range(2, n - len(ex)) if classify(I[k], 0) in ("al", "be")]
        noarc = [(j, k) for k in exs for j in hard0 + [1] if classify(I[j], 0) in ("al", "be") and W2(I[j], I[k]) and ok(I[j], I[k])]
        sys_ = []
        for x, p, skip in ((0, p1, 0), (1, p1, 0), (2, p2, 1), (3, p2, 1)):
            Ix = [u for k, u in enumerate(I) if k != skip and not (x < 2 and k in exs)]
            idx = [k for k in range(n) if k != skip and not (x < 2 and k in exs)]
            for key, tms in terms_for(p, Ix, x).items():
                sys_.append((len(key[1]) == 0, [tuple(idx[q] for q in tm_) for tm_ in tms]))
        conf = [(i, j) for i in range(n) for j in range(i + 1, n) if not ok(I[i], I[j])]
        t0 = time.time()
        if solver == "cpsat":
            from ortools.sat.python import cp_model
            md = cp_model.CpModel(); v = [md.NewBoolVar("") for _ in range(n)]
            md.Add(v[0] == 1); md.Add(v[1] == 1)
            for i, j in conf + noarc: md.AddBoolOr([v[i].Not(), v[j].Not()])
            pr = {}
            def lit(tm_):
                tm_ = tuple(sorted(set(tm_)))
                if len(tm_) == 1: return v[tm_[0]]
                if tm_ not in pr:
                    z = md.NewBoolVar("")
                    for q in tm_: md.AddImplication(z, v[q])
                    md.AddBoolOr([z] + [v[q].Not() for q in tm_]); pr[tm_] = z
                return pr[tm_]
            for tgt, tms in sys_:
                ls = [lit(tm_) for tm_ in tms]
                if tgt: md.AddBoolXOr(ls if ls else [md.NewConstant(0)])
                elif ls: md.AddBoolXOr(ls + [md.NewConstant(1)])
            s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = W
            st = s.Solve(md); status = s.StatusName(st)
            sol = [k for k in range(n) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) and s.Value(v[k])]
        else:
            from pysat.solvers import Cadical153
            from pysat.formula import IDPool
            pool = IDPool(); cl_ = []; v = [pool.id(("v", k)) for k in range(n)]
            cl_ += [[v[0]], [v[1]]] + [[-v[i], -v[j]] for i, j in conf + noarc]
            def lit(tm_):
                tm_ = tuple(sorted(set(tm_)))
                if len(tm_) == 1: return v[tm_[0]]
                z = pool.id(("z",) + tm_)
                cl_.extend([[-z, v[q]] for q in tm_]); cl_.append([z] + [-v[q] for q in tm_]); return z
            empty = False
            for c_, (tgt, tms) in enumerate(sys_):
                ls = [lit(tm_) for tm_ in tms]
                if not ls:
                    empty |= tgt; continue
                acc = ls[0]
                for k_, l2 in enumerate(ls[1:]):
                    y = pool.id(("x", c_, k_))
                    cl_.extend([[-y, acc, l2], [-y, -acc, -l2], [y, -acc, l2], [y, acc, -l2]]); acc = y
                cl_.append([acc] if tgt else [-acc])
            if empty: status, sol = "INFEASIBLE(empty)", []
            else:
                with Cadical153(bootstrap_with=cl_) as S:
                    rr = S.solve(); status = "FEASIBLE" if rr else "INFEASIBLE"
                    sol = [k for k in range(n) if rr and S.get_model()[v[k] - 1] > 0]
        rec = dict(n_extra=len(ex), p1=[sorted(p1[0]), sorted(p1[1])], p2=[sorted(p2[0]), sorted(p2[1])], n=n, status=status,
                   time=round(time.time() - t0, 1), sol=[[sorted(I[k][0]), sorted(I[k][1])] for k in sol])
        results.append(rec); print(json.dumps({k: v_ for k, v_ in rec.items() if k != "sol"}), flush=True)
        if OPT.get('stop') and rec['sol']: break
json.dump(results, open(f"logs/conjK2_{a}_{b}_{solver}{'_extra0' if EXTRA else ''}{'_pick' + OPT['pick'] if 'pick' in OPT else ''}.json", "w"))
print("ALL", a, b, solver, [r["status"] for r in results])
