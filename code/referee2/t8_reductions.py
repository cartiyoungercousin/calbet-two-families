"""Item 9 (agent F): Lemma XS exchange moves, Lemma SD shrinking decompositions, core classification spot-check."""
import json, random, sys, time, itertools, os
import numpy as np
import rlib

rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 21)
log = open("logs/t8_reductions.jsonl", "w")
S = {}
t0 = time.time()


def fsym(a, b):
    lo, hi = min(a, b), max(a, b)
    return 0 if lo < 2 else rlib.f_ab(lo, hi)


def down(F):
    D = {frozenset()}
    for T in F.Tset:
        D.add(T)
        for u in T:
            D.add(frozenset([u]))
    return D


def pool_families():
    out = [rlib.mkfam(r) for r in rlib.stored()]
    for t in range(600):
        a = rng.choice([3, 4, 5]); b = a + rng.choice([0, 1, 2]); n = a + b - 2
        out.append((f"rand{t}", rlib.random_valid(a, b, n + rng.choice([1, 2, 3]), rng, tries=300, maxm=20)))
    return out


# ------------------------------------------------ Lemma XS
xs = dict(attempts=0, all_admissible=0, valid_after=0, invalid_after=0, splitter_after=0, T_changed=0,
          control_tests=0, control_invalid=0)
pool = pool_families()
for name, F in pool:
    if F.m < 2 or F.m > 40:
        continue
    D = down(F)
    for x in [p for p in F.X if p not in F.U][:3]:
        I0 = [j for j in range(F.m) if x not in F.Y[j]]
        if not I0:
            continue
        xs["attempts"] += 1
        moves = {}
        nonadm = {}
        for j in I0:
            cand = []
            bad = []
            # A-moves
            pool_pts = [p for p in F.X if p not in F.B[j] and p != x]
            for R in itertools.combinations(pool_pts, F.a - 3):
                newA = F.T[j] | {x} | set(R)
                ok = all((newA & F.B[i]) not in D for i in range(F.m) if i != j and x not in F.B[i])
                (cand if ok else bad).append(('A', frozenset(newA)))
            pool_pts = [p for p in F.X if p not in F.A[j] and p != x]
            for R in itertools.combinations(pool_pts, F.b - 3):
                newB = F.T[j] | {x} | set(R)
                ok = all((F.A[i] & newB) not in D for i in range(F.m) if i != j and x not in F.A[i])
                (cand if ok else bad).append(('B', frozenset(newB)))
            moves[j] = cand
            nonadm[j] = bad
        if not all(moves[j] for j in I0):
            continue
        xs["all_admissible"] += 1
        for rep in range(3):
            A = list(F.A); B = list(F.B)
            for j in I0:
                side, s = rng.choice(moves[j])
                if side == 'A':
                    A[j] = s
                else:
                    B[j] = s
            G = rlib.Fam([(sorted(A[i]), sorted(B[i])) for i in range(F.m)], F.a, F.b)
            v = rlib.valid_literal(G)
            xs["valid_after" if v else "invalid_after"] += 1
            if not v:
                log.write(json.dumps(dict(xs_invalid=name, x=x)) + "\n")
            if any(G.T[i] != F.T[i] for i in range(F.m)):
                xs["T_changed"] += 1
            if x not in G.U and all(x in Y for Y in G.Y):
                xs["splitter_after"] += 1
        # control: replace one admissible move by a non-admissible one
        js = [j for j in I0 if nonadm[j]]
        if js:
            j0 = rng.choice(js)
            A = list(F.A); B = list(F.B)
            for j in I0:
                side, s = rng.choice(nonadm[j] if j == j0 else moves[j])
                if side == 'A':
                    A[j] = s
                else:
                    B[j] = s
            G = rlib.Fam([(sorted(A[i]), sorted(B[i])) for i in range(F.m)], F.a, F.b)
            xs["control_tests"] += 1
            xs["control_invalid"] += (not rlib.valid_literal(G))
S["XS"] = xs

# ------------------------------------------------ Lemma SD (random partitions / choices, own down-sets)
sd = dict(trials=0, found=0, type_fail=0, size_identity_fail=0, bound_vs_f_fail=0, onesided_found=0, onesided_bound_fail=0)
for name, F in pool:
    if F.m < 2 or F.m > 40 or F.a < 3 or F.b < 3:
        continue
    for t in range(40):
        sd["trials"] += 1
        I1 = [i for i in range(F.m) if rng.random() < 0.5] if t % 4 else list(range(F.m))
        I2 = [i for i in range(F.m) if i not in I1]
        s = {i: rng.choice(sorted(F.S[i])) for i in I1}
        c = {i: rng.choice(sorted(F.C[i])) for i in I2}
        F1 = rlib.Fam([(sorted(F.A[i] - {s[i]}), sorted(F.B[i])) for i in I1], F.a - 1, F.b)
        F2 = rlib.Fam([(sorted(F.A[i]), sorted(F.B[i] - {c[i]})) for i in I2], F.a, F.b - 1)
        v1 = (not I1) or rlib.valid_literal(F1)
        v2 = (not I2) or rlib.valid_literal(F2)
        if not (v1 and v2):
            continue
        sd["found"] += 1
        if not I2:
            sd["onesided_found"] += 1
            if len(I1) > fsym(F.a - 1, F.b):
                sd["onesided_bound_fail"] += 1
        if any(len(F1.T[i]) != 2 for i in range(F1.m)) or any(len(F2.T[i]) != 2 for i in range(F2.m)):
            sd["type_fail"] += 1
        if len(I1) + len(I2) != F.m:
            sd["size_identity_fail"] += 1
        if len(I1) > fsym(F.a - 1, F.b) or len(I2) > fsym(F.a, F.b - 1):
            sd["bound_vs_f_fail"] += 1
        log.write(json.dumps(dict(sd=name, m=F.m, m1=len(I1), m2=len(I2))) + "\n")
        break
S["SD"] = sd

# ------------------------------------------------ spot-check F's logged cores
cc = dict(cores=0, invalid=0, wrong_type=0, has_splitter=0, a_le_4=0, restricted=0, O1=0, thmU=0, mergeable=0)
p = os.path.join(rlib.CB, "f", "logs", "reduce_hard.jsonl")
if os.path.exists(p):
    for line in open(p):
        r = json.loads(line)
        for core in r.get("cores", []):
            G = rlib.Fam(core["items"], core["a"], core["b"])
            cc["cores"] += 1
            if not rlib.valid_literal(G):
                cc["invalid"] += 1
            if min(G.a, G.b) <= 4:
                cc["a_le_4"] += 1
            if len(G.X) <= G.n:
                cc["restricted"] += 1
            if len(G.X) == G.n + 1 and set(G.X) - G.U:
                cc["O1"] += 1
            if all(G.U <= Y for Y in G.Y):
                cc["thmU"] += 1
            if [x for x in G.X if x not in G.U and all(x in Y for Y in G.Y)]:
                cc["has_splitter"] += 1
            nonU = [x for x in G.X if x not in G.U]
            if any(not any(x in Y and y in Y for Y in G.Y) for x, y in itertools.combinations(nonU, 2)):
                cc["mergeable"] += 1
S["F_cores_hard"] = cc
S["secs"] = round(time.time() - t0)
print(json.dumps(S))
log.write(json.dumps(dict(summary=S)) + "\n")
