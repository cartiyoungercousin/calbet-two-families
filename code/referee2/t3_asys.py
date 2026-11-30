"""Item 3: A-systems. (P1), Theorem A_n, Ghost Lemma (random A-systems, no validity), own Theorem A recursion
with every node re-checked by a direct c-rank computation, the rule-(i) size guard, the A-only fold, P1-obstruction data."""
import json, random, sys, time, itertools, os
from math import comb
import numpy as np
import gf, rlib

rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
part = sys.argv[1] if len(sys.argv) > 1 else "all"
UNGUARDED = len(sys.argv) > 3 and sys.argv[3] == "unguarded"
log = open(f"logs/t3_asys_{part}{'_unguarded' if len(sys.argv) > 3 else ''}.jsonl", "w")


def W(o):
    log.write(json.dumps(o) + "\n"); log.flush()


def crank(sysA, N, reps=2):
    """generic c-rank of A-system (list of (A,T)) in dimension N; max over reps random points."""
    if not sysA:
        return 0
    pts = sorted(set().union(*[A for A, T in sysA]))
    best = 0
    for _ in range(reps):
        a = len(sysA[0][0])
        if a > N or a < 2:
            return 0
        phi = {x: gf.rndvec(N, rng) for x in pts}
        Fm = rlib.alt_rand(N, rng)
        C = rlib.cvecs([A for A, T in sysA], phi, Fm, N)
        best = max(best, gf.rank(np.array(C, dtype=np.int64)))
        if best == len(sysA):
            break
    return best


def P1(sysA):
    Ts = set(T for A, T in sysA)
    for j, (Aj, Tj) in enumerate(sysA):
        Sj = Aj - Tj
        for i, (Ai, Ti) in enumerate(sysA):
            if i != j and Sj <= Ai and (Ai - Sj) in Ts:
                return False
    return True


def asys(F):
    return [(F.A[i], F.T[i]) for i in range(F.m)]


S = {}
t0 = time.time()

# ------------------------------------------------ (a) Theorem A_n
if part in ("all", "An"):
    viol = dict(tests=0, P1_fail=0, idsub_fail=0, crank_fail=0, bound_fail=0)
    for t in range(400):
        a = rng.choice([3, 4, 4, 5]); b = a + rng.choice([0, 1, 2, 3]); n = a + b - 2
        N = n + rng.choice([1, 2, 3, 4])
        # greedy, A inside [n], B anywhere in [N]
        items = []
        for _ in range(500):
            T = set(rng.sample(range(n), 2))
            Sx = set(rng.sample([x for x in range(n) if x not in T], a - 2))
            Cx = set(rng.sample([x for x in range(N) if x not in T | Sx], b - 2))
            cand = rlib.Fam(items + [(sorted(T | Sx), sorted(T | Cx))], a, b)
            if rlib.valid_literal(cand):
                items.append((sorted(T | Sx), sorted(T | Cx)))
            if len(items) >= 40:
                break
        F = rlib.Fam(items, a, b)
        if F.m < 2:
            continue
        viol["tests"] += 1
        sa = asys(F)
        if not P1(sa):
            viol["P1_fail"] += 1
        # coordinate construction: phi = e_x, F = sum_{P in calT} e_P^*
        phi = {x: np.eye(n, dtype=np.int64)[x] for x in range(n)}
        Fm = np.zeros((n, n), dtype=np.int64)
        for P in F.Tset:
            p, q = sorted(P); Fm[p, q] = Fm[q, p] = 1
        C = rlib.cvecs(F.A, phi, Fm, n)
        _, idx = rlib.combos(n, a - 2)
        sub = np.array([[C[i][idx[tuple(sorted(F.S[j]))]] for j in range(F.m)] for i in range(F.m)])
        if not (sub == np.eye(F.m, dtype=np.int64)).all():
            viol["idsub_fail"] += 1
        if gf.rank(np.array(C)) != F.m:
            viol["crank_fail"] += 1
        if F.m > rlib.f_ab(a, b):
            viol["bound_fail"] += 1
        W(dict(part="An", a=a, b=b, N=N, m=F.m, f=rlib.f_ab(a, b)))
    # A_n for P1 A-systems without validity: identity-submatrix argument only needs (P1)
    p1t = p1bad = 0
    for t in range(300):
        a = rng.choice([3, 4, 5]); N = rng.randrange(a + 1, a + 5)
        sysA = []
        for _ in range(60):
            A = frozenset(rng.sample(range(N), a)); T = frozenset(rng.sample(sorted(A), 2))
            cand = sysA + [(A, T)]
            if len(set(x[0] for x in cand)) == len(cand) and P1(cand):
                sysA = cand
        if len(sysA) < 2:
            continue
        p1t += 1
        if crank(sysA, N) != len(sysA):
            p1bad += 1
    viol["P1_systems_tests"] = p1t; viol["P1_systems_dependent"] = p1bad
    S["Theorem_An"] = viol

# ------------------------------------------------ (b) Ghost Lemma on random A-systems (no validity)
if part in ("all", "ghost"):
    g = dict(tests=0, hyp=0, concl_fail=0)
    while time.time() - t0 < 120 and g["tests"] < 1500:
        a = rng.choice([3, 4, 5]); N = rng.randrange(a + 1, a + 4)
        npts = N + rng.randrange(1, 4)
        Tpool = [frozenset(rng.sample(range(npts), 2)) for _ in range(rng.randrange(1, 4))]
        Tpts = set().union(*Tpool)
        m = rng.randrange(2, 12)
        sysA = []
        for _ in range(m):
            T = rng.choice(Tpool)
            rest = [x for x in range(npts) if x not in T]
            if len(rest) < a - 2:
                break
            A = frozenset(T | set(rng.sample(rest, a - 2)))
            if A not in [x[0] for x in sysA]:
                sysA.append((A, T))
        if len(sysA) < 2:
            continue
        cand = [x for x in set().union(*[A for A, T in sysA]) if x not in set().union(*[T for A, T in sysA])]
        if not cand:
            continue
        Gam = set(rng.sample(cand, rng.randrange(1, min(len(cand), 3) + 1)))
        if len(Gam) >= N:
            continue
        g["tests"] += 1
        groups = {}
        for A, T in sysA:
            R = frozenset(A & Gam)
            groups.setdefault(R, []).append((A - R, T))
        hyp = all(crank(grp, N - len(Gam)) == len(grp) for grp in groups.values())
        if hyp:
            g["hyp"] += 1
            if crank(sysA, N, reps=3) != len(sysA):
                g["concl_fail"] += 1
                W(dict(part="ghost_fail", sys=[[sorted(A), sorted(T)] for A, T in sysA], Gam=sorted(Gam), N=N))
    S["Ghost_random"] = g

# ------------------------------------------------ (c) own Theorem A recursion, every node re-checked
def recurse(sysA, N, deadline, memo, trace):
    key = (frozenset(sysA), N)
    if key in memo:
        return memo[key]
    res = None
    if len(sysA) <= 1:
        if len(sysA) == 0 or len(sysA[0][0]) <= N or UNGUARDED:
            res = "i"
        else:
            trace["i_oversize"] += 1
    if res is None:
        pts = set().union(*[A for A, T in sysA])
        if len(pts) <= N and P1(sysA):
            res = "ii"
    if res is None and time.time() < deadline:
        Tp = set().union(*[T for A, T in sysA])
        for x in sorted(pts - Tp):
            s1 = [(A - {x}, T) for A, T in sysA if x in A]
            s2 = [(A, T) for A, T in sysA if x not in A]
            if N - 1 < 0:
                break
            r1 = recurse(s1, N - 1, deadline, memo, trace)
            if not r1:
                continue
            r2 = recurse(s2, N - 1, deadline, memo, trace)
            if r2:
                res = "iv"
                break
    memo[key] = res
    if res:
        trace["nodes"].append((sysA, N, res))
    return res


if part in ("all", "rec", "rec_hard"):
    rr = dict(fams=0, certified=0, node_checks=0, node_fail=0, i_oversize=0, top_crank_fail=0, by_rule={})
    if part == "rec_hard":
        recs = []
        for fn in sorted(os.listdir(rlib.CB + "/d/logs")):
            if fn.startswith("hard_") and fn.endswith(".jsonl"):
                recs += rlib.load_jsonl("d/logs/" + fn, limit=40)
    else:
        recs = rlib.stored()
    for rec in recs:
        if time.time() - t0 > 150:
            rr["timeout"] = True
            break
        name, F = rlib.mkfam(rec)
        if F.m > 50:
            continue
        rr["fams"] += 1
        trace = dict(nodes=[], i_oversize=0)
        res = recurse(asys(F), F.n, time.time() + 2.0, {}, trace)
        rr["i_oversize"] += trace["i_oversize"]
        if res:
            rr["certified"] += 1
            rr["by_rule"][res] = rr["by_rule"].get(res, 0) + 1
            for sysA, N, rule in trace["nodes"]:
                if len(sysA) >= 1:
                    rr["node_checks"] += 1
                    if crank(sysA, N) != len(sysA):
                        rr["node_fail"] += 1
                        W(dict(part="node_fail", name=name, rule=rule, N=N, sys=[[sorted(A), sorted(T)] for A, T in sysA]))
            if crank(asys(F), F.n) != F.m:
                rr["top_crank_fail"] += 1
        W(dict(part="rec", name=name, m=F.m, cert=res))
    S["recursion_" + part + ("_unguarded" if UNGUARDED else "")] = rr

# ------------------------------------------------ (d) oversize rule-(i) example: does it really break?
if part in ("all", "oversize"):
    # single item with |A| > N has c = 0: rule (i) must carry |A_i| <= N.
    sysA = [(frozenset(range(5)), frozenset({0, 1}))]
    S["single_item_oversize_crank"] = crank(sysA, 4)
    S["single_item_ok_crank"] = crank(sysA, 5)

# ------------------------------------------------ (e) P1-obstruction data
if part in ("all", "p1data"):
    out = []
    for fn in ["p1_dependent_3_5.json", "p1_dependent_4_6.json", "p1_dependent_4_7.json"]:
        d = json.load(open(os.path.join(rlib.CB, "e/data", fn)))
        sysA = [(frozenset(A), frozenset(T)) for A, T in d["system"]]
        N = d["dim"]; a = d["a"]
        pts = set().union(*[A for A, T in sysA]); Tp = set().union(*[T for A, T in sysA])
        out.append(dict(file=fn, m=len(sysA), P1=P1(sysA), all_T=(pts == Tp), npts=len(pts), N=N,
                        Tsubset=all(T <= A for A, T in sysA), distinct=len(set(A for A, T in sysA)) == len(sysA),
                        crank=crank(sysA, N, reps=3), g=rlib.g_nk(N, a - 2)))
    S["p1_obstruction"] = out

# ------------------------------------------------ (f) A-only fold lemma, random pi
if part in ("all", "fold"):
    fo = dict(tests=0, acyclic=0, fail=0)
    for rec in rlib.stored():
        name, F = rlib.mkfam(rec)
        if F.m > 40:
            continue
        n = F.n
        ptsA = sorted(set().union(*F.A))
        for _ in range(60):
            pi = {}
            okc = True
            for x in rng.sample(ptsA, len(ptsA)):
                used = {pi[y] for A in F.A if x in A for y in A if y in pi}
                free = [c for c in range(n) if c not in used]
                if not free:
                    okc = False; break
                pi[x] = rng.choice(free)
            if not okc:
                continue
            fo["tests"] += 1
            img = lambda s: frozenset(pi[x] for x in s)
            piT = set(img(T) for T in F.T)
            bad = {(i, j) for i in range(F.m) for j in range(F.m) if i != j
                   and img(F.S[j]) <= img(F.A[i]) and (img(F.A[i]) - img(F.S[j])) in piT}
            # acyclicity
            adj = {i: [j for (i2, j) in bad if i2 == i] for i in range(F.m)}
            color = {}
            def dfs(u):
                color[u] = 1
                for v in adj[u]:
                    if color.get(v) == 1 or (v not in color and dfs(v)):
                        return True
                color[u] = 2
                return False
            cyc = any(dfs(u) for u in range(F.m) if u not in color)
            if cyc:
                continue
            fo["acyclic"] += 1
            phi = {x: np.eye(n, dtype=np.int64)[pi[x]] for x in ptsA}
            Fm = np.zeros((n, n), dtype=np.int64)
            for P in piT:
                p, q = sorted(P); Fm[p, q] = Fm[q, p] = 1
            C = rlib.cvecs(F.A, phi, Fm, n)
            if gf.rank(np.array(C)) != F.m:
                fo["fail"] += 1
    S["fold"] = fo

S["secs"] = round(time.time() - t0)
print(json.dumps(S))
W(dict(summary=S))
