"""Exhaustive small families (every valid family containing a fixed item 0; S_N is transitive on items,
so every isomorphism class is met). Tests: Lemma N (generic det M), own Prop 4 search + end to end,
D2 bound, Theorem A_n, guarded Theorem A recursion with node re-check, splitter factorisation.
Usage: t7_exh.py a b N [shard nshards]"""
import json, random, sys, time, itertools
from math import comb
import numpy as np
import gf, rlib, cert

a, b, N = map(int, sys.argv[1:4])
shard, nsh = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, 1)
rng = random.Random(100 + shard)
n = a + b - 2
f = rlib.f_ab(a, b)

items = []
for T in itertools.combinations(range(N), 2):
    rest = [x for x in range(N) if x not in T]
    for Sx in itertools.combinations(rest, a - 2):
        rest2 = [x for x in rest if x not in Sx]
        for Cx in itertools.combinations(rest2, b - 2):
            A = frozenset(T + Sx); B = frozenset(T + Cx)
            items.append((A, B, frozenset(T)))
# put the canonical item first
items.sort(key=lambda it: (sorted(it[2]), sorted(it[0]), sorted(it[1])))
I0 = 0


def ok_add(fam, k):
    A, B, T = items[k]
    Ts = [items[i][2] for i in fam] + [T]
    for i in fam:
        Ai, Bi, Ti = items[i]
        W1 = Ai & B; W2 = A & Bi
        for Tk in Ts:
            if W1 <= Tk or W2 <= Tk:
                return False
    # old pairs against new T
    for i in fam:
        for j in fam:
            if i != j and (items[i][0] & items[j][1]) <= T:
                return False
    return True


fams = []


ENUM_CAP = 90.0
truncated = [False]


def rec(fam, start):
    fams.append(tuple(fam))
    if len(fam) >= f + 1:
        return
    if time.time() - t0 > ENUM_CAP:
        truncated[0] = True
        return
    for k in range(start, len(items)):
        if ok_add(fam, k):
            fam.append(k)
            rec(fam, k + 1)
            fam.pop()


t0 = time.time()
rec([I0], 1)
enum_secs = time.time() - t0
sizes = {}
for fm in fams:
    sizes[len(fm)] = sizes.get(len(fm), 0) + 1


def P1(sysA):
    Ts = set(T for A, T in sysA)
    for j, (Aj, Tj) in enumerate(sysA):
        Sj = Aj - Tj
        for i, (Ai, Ti) in enumerate(sysA):
            if i != j and Sj <= Ai and (Ai - Sj) in Ts:
                return False
    return True


def crank(sysA, NN):
    aa = len(sysA[0][0])
    if aa > NN:
        return 0
    pts = sorted(set().union(*[A for A, T in sysA]))
    phi = {x: gf.rndvec(NN, rng) for x in pts}
    C = rlib.cvecs([A for A, T in sysA], phi, rlib.alt_rand(NN, rng), NN)
    return gf.rank(np.array(C, dtype=np.int64))


def recur(sysA, NN, memo, nodes):
    key = (frozenset(sysA), NN)
    if key in memo:
        return memo[key]
    res = False
    if len(sysA) == 0 or (len(sysA) == 1 and len(sysA[0][0]) <= NN):
        res = True
    elif len(sysA) >= 2:
        pts = set().union(*[A for A, T in sysA])
        if len(pts) <= NN and P1(sysA):
            res = True
        else:
            Tp = set().union(*[T for A, T in sysA])
            for x in sorted(pts - Tp):
                s1 = [(A - {x}, T) for A, T in sysA if x in A]
                s2 = [(A, T) for A, T in sysA if x not in A]
                if recur(s1, NN - 1, memo, nodes) and recur(s2, NN - 1, memo, nodes):
                    res = True
                    break
    memo[key] = res
    if res and sysA:
        nodes.append((sysA, NN))
    return res


st = dict(a=a, b=b, N=N, f=f, items=len(items), families=len(fams), sizes=sizes, enum_secs=round(enum_secs, 1),
          enum_truncated=truncated[0],
          shard=shard, nshards=nsh, tested=0, invalid=0, over_f=0, lemmaN_zero=0, prop4_found=0, prop4_none=0,
          prop4_e2e_fail=0, D2_hyp=0, D2_viol=0, An_hyp=0, An_fail=0, rec_cert=0, rec_node_fail=0,
          split_fams=0, split_fail=0, retried_ok=0)
fails = []
t1 = time.time()
for idx, fm in enumerate(fams):
    if idx % nsh != shard:
        continue
    if time.time() - t0 > 170:
        st["timeout_at"] = idx
        break
    F = rlib.Fam([(sorted(items[k][0]), sorted(items[k][1])) for k in fm], a, b)
    st["tested"] += 1
    if not rlib.valid_literal(F):
        st["invalid"] += 1
        continue
    if F.m > f:
        st["over_f"] += 1
        fails.append(("over_f", F.items()))
    phi = rlib.generic_phi(F.X, n, rng)
    if gf.det(rlib.meet_matrix(F, phi, rlib.alt_rand(n, rng))) == 0:
        phi = rlib.generic_phi(F.X, n, rng)
        if gf.det(rlib.meet_matrix(F, phi, rlib.alt_rand(n, rng))) == 0:
            st["lemmaN_zero"] += 1
            fails.append(("lemmaN", F.items()))
    if F.m >= 2:
        r = cert.solve_prop4(F, rng, tries=12)
        if r:
            st["prop4_found"] += 1
            tri, dg, M = cert.end_to_end(F, r["phib"], r["d"], r["pos"], rng)
            if not (tri and dg):
                tri, dg, M = cert.end_to_end(F, r["phib"], r["d"], r["pos"], rng)
                if tri and dg:
                    st["retried_ok"] += 1
                else:
                    st["prop4_e2e_fail"] += 1
                    fails.append(("e2e", F.items()))
        else:
            st["prop4_none"] += 1
            fails.append(("prop4_none", F.items()))
    # D2
    edges = [(i, j) for (i, j) in rlib.arcs(F) if (F.A[i] & F.B[j]) <= F.U]
    adj = {i: [j for (i2, j) in edges if i2 == i] for i in range(F.m)}
    color = {}

    def dfs(u):
        color[u] = 1
        for v in adj[u]:
            if color.get(v) == 1 or (v not in color and dfs(v)):
                return True
        color[u] = 2
        return False
    if not any(dfs(u) for u in range(F.m) if u not in color):
        st["D2_hyp"] += 1
        if F.m > comb(n - 2, a - 2):
            st["D2_viol"] += 1
            fails.append(("D2", F.items()))
    sysA = [(F.A[i], F.T[i]) for i in range(F.m)]
    if len(set().union(*F.A)) <= n:
        st["An_hyp"] += 1
        if crank(sysA, n) != F.m and crank(sysA, n) != F.m:
            st["An_fail"] += 1
            fails.append(("An", F.items()))
    nodes = []
    if recur(sysA, n, {}, nodes):
        st["rec_cert"] += 1
        for s, NN in nodes:
            if crank(s, NN) != len(s) and crank(s, NN) != len(s):
                st["rec_node_fail"] += 1
                fails.append(("recnode", F.items()))
                break
    spl = [x for x in F.X if x not in F.U and all(x in Y for Y in F.Y)]
    if spl and F.m >= 2:
        st["split_fams"] += 1
        x = spl[0]
        I1 = [i for i in range(F.m) if x in F.A[i]]; I2 = [i for i in range(F.m) if x in F.B[i]]
        F1 = rlib.Fam([(sorted(F.A[i] - {x}), sorted(F.B[i])) for i in I1], a - 1, b)
        F2 = rlib.Fam([(sorted(F.A[i]), sorted(F.B[i] - {x})) for i in I2], a, b - 1)
        okv = (not I1 or rlib.valid_literal(F1)) and (not I2 or rlib.valid_literal(F2))
        phi = rlib.generic_phi(F.X, n, rng)
        phi[x] = np.zeros(n, dtype=np.int64); phi[x][n - 1] = 1
        Fm = rlib.alt_rand(n, rng); Fm[n - 1, :] = 0; Fm[:, n - 1] = 0
        M = rlib.meet_matrix(F, phi, Fm)[np.ix_(I1 + I2, I1 + I2)]
        phq = {y: phi[y][:n - 1] for y in F.X}
        d1 = gf.det(rlib.meet_matrix(F1, phq, Fm[:n - 1, :n - 1], n=n - 1)) if I1 else 1
        d2 = gf.det(rlib.meet_matrix(F2, phq, Fm[:n - 1, :n - 1], n=n - 1)) if I2 else 1
        if not okv or M[:len(I1), len(I1):].any() or gf.det(M) != gf.mul(d1, d2):
            st["split_fail"] += 1
            fails.append(("split", F.items()))
st["test_secs"] = round(time.time() - t1)
st["fails"] = fails[:10]
st["n_fails"] = len(fails)
print(json.dumps(st))
with open(f"logs/t7_exh_{a}_{b}_{N}_s{shard}of{nsh}.json", "w") as fh:
    fh.write(json.dumps(st))
