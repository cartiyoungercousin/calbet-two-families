"""[x-variant: extra Pi items allowed at every constrained pair; that pair then fails through the zero Schur row of its designated p, enforced by forbidding arcs from its alpha/beta items into the extra Pi items.  Conflicts precomputed with numpy.]
Depth search: D' fails (generic) at both orientations of pairs 0,1,...,k-1, each with |Pi| = 1.
Starts from a conjK2 two-pair solution; for each further pair tries K-failing candidate p (random order).
usage: conjKk.py a b time workers start=conjK2.json [maxc=..] [seed=..]"""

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




import numpy as np
GI = {(u[0], u[1]): k for k, u in enumerate(allit)}
_A = np.array([sum(1 << z for z in u[0]) for u in allit], dtype=np.int64)
_B = np.array([sum(1 << z for z in u[1]) for u in allit], dtype=np.int64)
_PM = np.array([3 << (2 * k) for k in range(t)], dtype=np.int64)
def _pc(v):
    v = v - ((v >> 1) & 0x5555555555555555); v = (v & 0x3333333333333333) + ((v >> 2) & 0x3333333333333333)
    return (((v + (v >> 4)) & 0x0F0F0F0F0F0F0F0F) * 0x0101010101010101) >> 56
NI = len(allit)
BADM = np.zeros((NI, NI), dtype=bool); ARC = np.zeros((NI, NI), dtype=bool)
for s0 in range(0, NI, 500):
    _Wm = _A[s0:s0 + 500, None] & _B[None, :]
    c = _pc(_Wm)
    isT = np.zeros_like(c, dtype=bool)
    for q in _PM: isT |= (_Wm == q)
    BADM[s0:s0 + 500] = (c < 2) | isT
    ARC[s0:s0 + 500] = (c == 2) & ~isT
CONF = BADM | BADM.T
np.fill_diagonal(CONF, False)

# ---------------------------------------------------------------- depth search over T-pairs
fails = [r for r in json.load(open(f"logs/conjK_{a}_{b}_cpsat_gen.json")) if r["status"] in ("OPTIMAL", "FEASIBLE")]
G1 = list(pm_perms([0])); failset = set()
for r in fails:
    p = (fz(r["p"][0]), fz(r["p"][1]))
    for g in G1: failset.add(img(g, p))
def to_pair0(u, k):
    s_ = {2 * k: 0, 2 * k + 1: 1, 0: 2 * k, 1: 2 * k + 1}
    return (fz(s_.get(z, z) for z in u[0]), fz(s_.get(z, z) for z in u[1]))
def solve(fixed):
    """fixed: list of (pair index k, item p).  Returns a solution (list of items) or None."""
    ks = [k for k, _ in fixed]; ps = [p for _, p in fixed]
    pidx = [GI[p] for p in ps]
    okp = ~CONF[pidx].any(axis=0)
    I = list(ps) + [(u[0], u[1]) for g, u in enumerate(allit) if u[2] not in ks and okp[g]
                    and any(classify(u, 2 * k) != "o" for k in ks)]
    ex = [(u[0], u[1]) for g, u in enumerate(allit) if u[2] in ks and okp[g] and g not in pidx]
    I = I + ex
    n = len(I); sys_ = []
    gidx = np.array([GI[u] for u in I])
    sub = CONF[np.ix_(gidx, gidx)]
    confl = [(int(i), int(j)) for i, j in zip(*np.nonzero(np.triu(sub, 1)))]
    exs = set(range(n - len(ex), n)); exT = {q: I[q][0] & I[q][1] for q in exs}
    arcs = ARC[np.ix_(gidx, gidx)]
    noarc = []
    for e in exs:
        kk = [k for k in ks if exT[e] == frozenset((2 * k, 2 * k + 1))][0]
        for j in np.nonzero(arcs[:, e])[0]:
            j = int(j)
            if classify(I[j], 2 * kk) in ("al", "be") and not sub[j, e] and OPT.get('diag') != '1': noarc.append((j, e))
    for idx_k, (k, p) in enumerate(fixed):
        Ix = [u for q, u in enumerate(I) if q != idx_k]; idx = [q for q in range(n) if q != idx_k]   # extras of pair k are class Pi for k (ignored), al/be/o for the others
        for x in (2 * k, 2 * k + 1):
            for key, tms in terms_for(p, Ix, x).items():
                sys_.append((len(key[1]) == 0, [tuple(idx[q] for q in tm_) for tm_ in tms]))
    if OPT.get('solver') == 'sat':
        from pysat.solvers import Cadical153
        from pysat.formula import IDPool
        pool = IDPool(); cl_ = []; v = [pool.id(("v", q)) for q in range(n)]
        cl_ += [[v[q]] for q in range(len(ps))]
        cl_ += [[-v[i], -v[j]] for i, j in confl + noarc]
        def litS(tm_):
            tm_ = tuple(sorted(set(tm_)))
            if len(tm_) == 1: return v[tm_[0]]
            z = pool.id(("z",) + tm_)
            cl_.extend([[-z, v[q]] for q in tm_]); cl_.append([z] + [-v[q] for q in tm_]); return z
        for c_, (tgt, tms) in enumerate(sys_):
            ls = [litS(tm_) for tm_ in tms]
            if not ls:
                if tgt: return None, "INFEASIBLE"
                continue
            acc = ls[0]
            for k_, l2 in enumerate(ls[1:]):
                y = pool.id(("x", c_, k_))
                cl_.extend([[-y, acc, l2], [-y, -acc, -l2], [y, -acc, l2], [y, acc, -l2]]); acc = y
            cl_.append([acc] if tgt else [-acc])
        with Cadical153(bootstrap_with=cl_) as S_:
            if S_.solve():
                mdl = S_.get_model(); return [I[q] for q in range(n) if mdl[v[q] - 1] > 0], "FEAS"
            return None, "INFEASIBLE"
    from ortools.sat.python import cp_model
    md = cp_model.CpModel(); v = [md.NewBoolVar("") for _ in range(n)]
    for q in range(len(ps)): md.Add(v[q] == 1)
    for i, j in confl + noarc: md.AddBoolOr([v[i].Not(), v[j].Not()])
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
    st = s.Solve(md)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return [I[q] for q in range(n) if s.Value(v[q])], "FEAS"
    return None, s.StatusName(st)

import random as _r
rng = _r.Random(int(OPT.get('seed', 0)))
start = json.load(open(OPT['start'])) if 'start' in OPT else None       # list of conjK2 records with sol; use the first
if OPT.get('pairs'):
    # depth-2 mode: solve every (p1, p2) record of a conjK2 log (diag=1: extras free, only the designated
    # diagonals S_pp vanish = necessary condition for a same-p coordinate-compression failure)
    recs = json.load(open(OPT['pairs'])); lo, hi = map(int, OPT.get('range', '0:100000').split(':'))
    out = []
    for r in recs[lo:hi]:
        fx = [(0, (fz(r["p1"][0]), fz(r["p1"][1]))), (1, (fz(r["p2"][0]), fz(r["p2"][1])))]
        sol, stt = solve(fx)
        out.append(dict(p1=r["p1"], p2=r["p2"], status=stt, sol=[[sorted(A), sorted(B)] for A, B in sol] if sol else None))
        print(json.dumps({k: v for k, v in out[-1].items() if k != 'sol'}), flush=True)
    json.dump(out, open(f"logs/conjKkx_pairs_{a}_{b}_{OPT.get('diag', '0')}_{lo}.json", "w"))
    sys.exit(0)
rec0 = [r for r in start if r["sol"]][0]
fixed = [(0, (fz(rec0["p1"][0]), fz(rec0["p1"][1]))), (1, (fz(rec0["p2"][0]), fz(rec0["p2"][1])))]
maxc = int(OPT.get('maxc', 60)); log = []
for k in range(2, t):
    ps = [p for _, p in fixed]
    cands = [(u[0], u[1]) for u in allit if u[2] == k and all(ok(p, u) for p in ps) and to_pair0(u, k) in failset]
    rng.shuffle(cands); found = None; tried = 0; stats_ = {}
    for c in cands[:maxc]:
        tried += 1
        sol, stt = solve(fixed + [(k, c)])
        stats_[stt] = stats_.get(stt, 0) + 1
        if sol is not None:
            found = (c, sol); break
    print(json.dumps(dict(depth=k + 1, candidates=len(cands), tried=tried, statuses=stats_, found=found is not None)), flush=True)
    log.append(dict(depth=k + 1, candidates=len(cands), tried=tried, statuses=stats_,
                    sol=[[sorted(A), sorted(B)] for A, B in found[1]] if found else None))
    if not found: break
    fixed.append((k, found[0]))
json.dump(log, open(f"logs/conjKkx_{a}_{b}_s{OPT.get('seed', 0)}{'_sat' if OPT.get('solver') == 'sat' else ''}.json", "w"))
