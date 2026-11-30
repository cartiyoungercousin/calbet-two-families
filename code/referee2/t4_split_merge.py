"""Items 4, 7, 8: splitter factorisation, splitter deletion bound (arithmetic), merge reduction."""
import json, random, sys, time, itertools, os
from math import comb
import numpy as np
import gf, rlib

rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 9)
log = open("logs/t4_split_merge.jsonl", "w")
S = {}
t0 = time.time()


def fsym(a, b):
    """bound for a family of type (a,b) with the A<->B symmetry: f(min,max); 0 if min<2 (empty)."""
    lo, hi = min(a, b), max(a, b)
    if lo < 2:
        return 0
    return rlib.f_ab(lo, hi)


# ---------------------------------------------- item 7 arithmetic
ar = dict(checked=0, eq_when_b_gt_a=0, strict_when_b_eq_a=0, viol=0, pascal_viol=0, f_eq_g_viol=0)
for a in range(2, 41):
    for b in range(a, 46):
        n = a + b - 2
        ar["checked"] += 1
        if rlib.f_ab(a, b) != rlib.g_nk(n, a - 2):
            ar["f_eq_g_viol"] += 1
        lhs = fsym(a - 1, b) + fsym(a, b - 1)
        rhs = rlib.f_ab(a, b)
        if lhs > rhs:
            ar["viol"] += 1
        if b > a and lhs == rhs:
            ar["eq_when_b_gt_a"] += 1
        if b == a and lhs < rhs:
            ar["strict_when_b_eq_a"] += 1
for n in range(1, 60):
    for k in range(0, n + 1):
        if rlib.g_nk(n, k) != rlib.g_nk(n - 1, k) + (rlib.g_nk(n - 1, k - 1) if k >= 1 else 0):
            ar["pascal_viol"] += 1
ar["b_gt_a_cases"] = sum(1 for a in range(2, 41) for b in range(a + 1, 46))
ar["b_eq_a_cases"] = 39
ar["example_b_eq_a"] = [(a, 2 * fsym(a - 1, a), rlib.f_ab(a, a)) for a in range(2, 8)]
S["item7_arith"] = ar


# ---------------------------------------------- families with splitters
def splitters(F):
    return [x for x in F.X if x not in F.U and all(x in Y for Y in F.Y)]


def gen_splitter_family(a, b, N, rng, maxm=25):
    """random greedy valid family in which point 0 lies in every Y_i and not in U."""
    items = []
    for _ in range(800):
        T = set(rng.sample(range(1, N), 2))
        rest = [x for x in range(1, N) if x not in T]
        if rng.random() < 0.5:
            Sx = {0} | set(rng.sample(rest, a - 3)) if a >= 3 else None
            if Sx is None:
                continue
            Cx = set(rng.sample([x for x in rest if x not in Sx], b - 2))
        else:
            if b < 3:
                continue
            Cx = {0} | set(rng.sample(rest, b - 3))
            Sx = set(rng.sample([x for x in rest if x not in Cx], a - 2))
        it = (sorted(T | Sx), sorted(T | Cx))
        cand = rlib.Fam(items + [it], a, b)
        if rlib.valid_literal(cand):
            items.append(it)
        if len(items) >= maxm:
            break
    return rlib.Fam(items, a, b)


fams = []
for rec in rlib.stored():
    name, F = rlib.mkfam(rec)
    if splitters(F) and F.m <= 60:
        fams.append((name, F))
nstored = len(fams)
for t in range(150):
    a = rng.choice([3, 4, 4, 5]); b = a + rng.choice([0, 1, 2]); n = a + b - 2
    N = n + rng.choice([1, 2, 3])
    F = gen_splitter_family(a, b, N, rng)
    if F.m >= 2 and splitters(F):
        fams.append((f"gen{t}", F))

sp = dict(fams=len(fams), stored_with_splitter=nstored, valid1_fail=0, valid2_fail=0, type_fail=0, count_fail=0,
          zero_block_fail=0, factor_fail=0, rank_fail=0, bound_fail=0)
for name, F in fams:
    x = splitters(F)[0]
    I1 = [i for i in range(F.m) if x in F.A[i]]
    I2 = [i for i in range(F.m) if x in F.B[i]]
    if len(I1) + len(I2) != F.m or set(I1) & set(I2):
        sp["count_fail"] += 1
    F1 = rlib.Fam([(sorted(F.A[i] - {x}), sorted(F.B[i])) for i in I1], F.a - 1, F.b)
    F2 = rlib.Fam([(sorted(F.A[i]), sorted(F.B[i] - {x})) for i in I2], F.a, F.b - 1)
    if I1 and not rlib.valid_literal(F1):
        sp["valid1_fail"] += 1
    if I2 and not rlib.valid_literal(F2):
        sp["valid2_fail"] += 1
    if any(len(F1.T[i]) != 2 for i in range(F1.m)) or any(len(F2.T[i]) != 2 for i in range(F2.m)):
        sp["type_fail"] += 1
    if len(I1) > fsym(F.a - 1, F.b) or len(I2) > fsym(F.a, F.b - 1):
        sp["bound_fail"] += 1
    # factorisation at phi(x) = e_{n-1} in rad F
    n = F.n
    phi = {y: gf.rndvec(n, rng) for y in F.X}
    phi[x] = np.zeros(n, dtype=np.int64); phi[x][n - 1] = 1
    Fm = rlib.alt_rand(n, rng)
    Fm[n - 1, :] = 0; Fm[:, n - 1] = 0
    order = I1 + I2
    M = rlib.meet_matrix(F, phi, Fm)
    M = M[np.ix_(order, order)]
    k1 = len(I1)
    if M[:k1, k1:].any():
        sp["zero_block_fail"] += 1
    phiq = {y: phi[y][:n - 1] for y in F.X}
    Fq = Fm[:n - 1, :n - 1]
    d1 = gf.det(rlib.meet_matrix(F1, phiq, Fq, n=n - 1)) if I1 else 1
    d2 = gf.det(rlib.meet_matrix(F2, phiq, Fq, n=n - 1)) if I2 else 1
    if I1:
        if not (rlib.meet_matrix(F1, phiq, Fq, n=n - 1) == M[:k1, :k1]).all():
            sp["factor_fail"] += 1
    if I2:
        if not (rlib.meet_matrix(F2, phiq, Fq, n=n - 1) == M[k1:, k1:]).all():
            sp["factor_fail"] += 1
    if gf.det(M) != gf.mul(d1, d2):
        sp["factor_fail"] += 1
    if gf.rank(M) != F.m:
        sp["rank_fail"] += 1
    log.write(json.dumps(dict(item=4, name=name, m=F.m, m1=len(I1), m2=len(I2), detM=gf.det(M) != 0)) + "\n")
S["item4_7_splitter"] = sp


# ---------------------------------------------- item 8 merge
def merge(F, x, y, z):
    ren = lambda s: sorted({z if p in (x, y) else p for p in s})
    return rlib.Fam([(ren(F.A[i]), ren(F.B[i])) for i in range(F.m)], F.a, F.b)


mg = dict(pairs=0, valid_fail=0, size_fail=0, T_changed=0, W_rule_fail=0, special_fail=0, distinct_fail=0,
          control_U_pairs=0, control_U_invalid=0, control_coY_pairs=0, control_coY_bad=0)
pool = [rlib.mkfam(r) for r in rlib.stored()]
for t in range(200):
    a = rng.choice([3, 4, 5]); b = a + rng.choice([0, 1, 2]); n = a + b - 2
    pool.append((f"rand{t}", rlib.random_valid(a, b, n + rng.choice([2, 3, 4]), rng, tries=400, maxm=20)))
for name, F in pool:
    if F.m < 2 or F.m > 50:
        continue
    nonU = [p for p in F.X if p not in F.U]
    cands = [(x, y) for x, y in itertools.combinations(nonU, 2) if not any(x in Y and y in Y for Y in F.Y)]
    for (x, y) in cands[:3]:
        mg["pairs"] += 1
        z = x
        G = merge(F, x, y, z)
        if not rlib.valid_literal(G):
            mg["valid_fail"] += 1
        if any(len(G.A[i]) != F.a or len(G.B[i]) != F.b for i in range(F.m)):
            mg["size_fail"] += 1
        if any(G.T[i] != F.T[i] for i in range(F.m)):
            mg["T_changed"] += 1
        if len(set(G.A)) != G.m:
            mg["distinct_fail"] += 1
        for i in range(F.m):
            for j in range(F.m):
                Wo = {z if p in (x, y) else p for p in F.A[i] & F.B[j]}
                Wn = set(G.A[i] & G.B[j])
                if not (Wn == Wo or Wn == Wo | {z}):
                    mg["W_rule_fail"] += 1
        # specialisation: M(G) with phi(z)=v equals M(F) at phi(x)=phi(y)=v
        if F.m <= 30:
            phi = {p: gf.rndvec(F.n, rng) for p in F.X}
            phi[y] = phi[x].copy()
            Fm = rlib.alt_rand(F.n, rng)
            if not (rlib.meet_matrix(F, phi, Fm) == rlib.meet_matrix(G, phi, Fm)).all():
                mg["special_fail"] += 1
    # controls: merging a U point, or co-occurring points, can break things
    Ucands = [(x, y) for x in F.U for y in nonU if not any(x in Y and y in Y for Y in F.Y)]
    for (x, y) in Ucands[:2]:
        mg["control_U_pairs"] += 1
        G = merge(F, x, y, x)
        if not rlib.valid_literal(G):
            mg["control_U_invalid"] += 1
    co = [(x, y) for x, y in itertools.combinations(nonU, 2) if any(x in Y and y in Y for Y in F.Y)]
    for (x, y) in co[:2]:
        mg["control_coY_pairs"] += 1
        G = merge(F, x, y, x)
        if any(len(G.A[i]) != F.a or len(G.B[i]) != F.b or len(G.T[i]) != 2 for i in range(F.m)) or not rlib.valid_literal(G):
            mg["control_coY_bad"] += 1
S["item8_merge"] = mg
S["secs"] = round(time.time() - t0)
print(json.dumps(S))
log.write(json.dumps(dict(summary=S)) + "\n")
