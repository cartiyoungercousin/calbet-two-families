"""Item 1: Proposition 4. End-to-end tests of the implication (a)(b)(c) => M triangular, nonzero diagonal;
Remark 5 (no T-pair among the Q's of (c)); necessity of 'all Q' for singleton arcs; diagonal Laplace claim."""
import json, random, sys, time, itertools
import numpy as np
import gf, rlib, cert

rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 11)
which = sys.argv[1] if len(sys.argv) > 1 else "stored"
out = open(f"logs/t1_prop4_{which}.jsonl", "w")


def families():
    if which == "stored":
        for rec in rlib.stored():
            yield rlib.mkfam(rec)
    elif which == "hard":
        import os
        for fn in sorted(os.listdir(rlib.CB + "/d/logs")):
            if fn.startswith("hard_") and fn.endswith(".jsonl"):
                for rec in rlib.load_jsonl("d/logs/" + fn, limit=60):
                    yield rlib.mkfam(rec)
    elif which == "random":
        for t in range(300):
            a = rng.choice([3, 3, 4, 4, 5])
            b = a + rng.choice([0, 0, 1, 2])
            n = a + b - 2
            N = n + rng.choice([0, 1, 1, 2, 3])
            F = rlib.random_valid(a, b, N, rng, tries=600, maxm=30)
            yield (f"rand{t}_{a}_{b}_{N}", F)


stats = dict(fams=0, remark5_viol=0, cert=0, e2e_fail=0, onlyW_nonzero=0, onlyW_tests=0, laplace_viol=0)
t0 = time.time()
for name, F in families():
    if F.m < 2 or F.m > 60:
        continue
    assert rlib.valid_literal(F), name
    stats["fams"] += 1
    # Remark 5 over random orders: no T-pair is ever forced to zero
    for _ in range(5):
        order = rng.sample(range(F.m), F.m)
        pos = {it: k for k, it in enumerate(order)}
        if cert.zero_pairs(F, pos) & F.Tset:
            stats["remark5_viol"] += 1
    res = cert.solve_prop4(F, rng, tries=30)
    rec = dict(name=name, m=F.m, a=F.a, b=F.b, X=len(F.X), U=len(F.U))
    if res:
        stats["cert"] += 1
        tri, dg, M = cert.end_to_end(F, res["phib"], res["d"], res["pos"], rng)
        rec.update(d=res["d"], ghosts=len(res["ghosts"]), tri=tri, diag=dg, rankM=gf.rank(M))
        if not (tri and dg):
            stats["e2e_fail"] += 1
        # Laplace claim: det phi(Y_i) != 0 iff phib(Y_i) spans W  (test on this phib with fresh rho)
        n, d = F.n, res["d"]
        phi = {x: np.concatenate([res["phib"][x], gf.rndvec(n - d, rng)]) for x in F.X}
        for i in range(F.m):
            dY = gf.det(np.array([phi[x] for x in sorted(F.Y[i])]).T)
            sp = gf.rank(np.array([res["phib"][x] for x in sorted(F.Y[i])])) == d
            if (dY != 0) != sp:
                stats["laplace_viol"] += 1
        # adversarial: impose only Q = W (not all Q containing W) on singleton backward arcs
        pos = res["pos"]
        reqW = set()
        has_single = False
        for i in range(F.m):
            for j in range(F.m):
                if i != j and pos[j] < pos[i]:
                    W = F.A[i] & F.B[j]
                    if len(W) == 2:
                        reqW.add(frozenset(W))
                    elif len(W) == 1:
                        has_single = True
        if has_single:
            stats["onlyW_tests"] += 1
            phib = cert.place(F.X, reqW, d, set(), rng, first=sorted(F.U))
            okab = cert.check_abc(F, phib, d, reqW)[0]
            if okab:
                tri2, dg2, _ = cert.end_to_end(F, phib, d, pos, rng)
                if not tri2:
                    stats["onlyW_nonzero"] += 1
            rec["onlyW_ok_ab"] = okab
    else:
        rec.update(cert=False)
    out.write(json.dumps(rec) + "\n")
    out.flush()
    if time.time() - t0 > 160:
        stats["timeout"] = True
        break
stats["secs"] = round(time.time() - t0)
print(which, json.dumps(stats))
out.write(json.dumps(dict(summary=stats)) + "\n")
