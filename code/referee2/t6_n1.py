"""Item 6: refutation of Lemma N1 (zero block), N1+ with dummies, Proposition Q, Corollary D2."""
import json, random, sys, time, itertools, os
from math import comb
import numpy as np
import gf, rlib, cert

rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 8)
part = sys.argv[1] if len(sys.argv) > 1 else "cex"
log = open(f"logs/t6_n1_{part}.jsonl", "w")
S = {}
t0 = time.time()


def NK(F, Kx, ndummy, lam=None, reps=1, zero_classes=()):
    """N_K: points of Kx -> coordinate vectors, dummies take the remaining coordinates,
    other points generic; Lambda_K = sum over T-pairs inside Kx of lam_P e_P^*."""
    n = F.n
    assert len(Kx) + ndummy == n
    coord = {x: k for k, x in enumerate(sorted(Kx))}
    best = None
    for _ in range(reps):
        phi = {}
        for x in F.X:
            if x in coord:
                v = np.zeros(n, dtype=np.int64); v[coord[x]] = 1
            else:
                v = gf.rndvec(n, rng)
            phi[x] = v
        Fm = np.zeros((n, n), dtype=np.int64)
        lamv = {}
        for P in F.Tset:
            if P <= set(Kx):
                p, q = sorted(P)
                val = 0 if P in zero_classes else (lam[P] if lam else gf.rnd(rng))
                lamv[P] = val
                Fm[coord[p], coord[q]] = Fm[coord[q], coord[p]] = val
        M = rlib.meet_matrix(F, phi, Fm)
        best = (M, phi, Fm, coord, lamv) if best is None or gf.rank(M) > gf.rank(best[0]) else best
    return best


def partner(F, x):
    for T in F.Tset:
        if x in T:
            return next(iter(T - {x}))


# ------------------------------------------------------------ A: the four counterexamples
if part == "cex":
    out = []
    for name, F in [rlib.mkfam(r) for r in rlib.load_json("d/data/n1_counterexamples.json")]:
        rec = dict(name=name, a=F.a, b=F.b, m=F.m, valid=rlib.valid_literal(F), X=len(F.X), n=F.n,
                   pm=len(F.Tset) * 2 == len(F.X) == len(F.U))
        exc, exc_formula, zb_ok, ranks = [], [], True, []
        for x in F.X:
            v = partner(F, x)
            R = [i for i in range(F.m) if v in F.A[i]]
            C = [j for j in range(F.m) if v in F.B[j]]
            exc.append(len(R) + len(C) - F.m)
            exc_formula.append(sum(1 for i in range(F.m) if v in F.T[i]) - sum(1 for i in range(F.m) if F.Y[i] == set(F.X) - {v}))
            M, *_ = NK(F, [p for p in F.X if p != x], 0, reps=3)
            if M[np.ix_(R, C)].any():
                zb_ok = False
            ranks.append(gf.rank(M))
        rec.update(excess=exc, excess_formula_agrees=(exc == exc_formula), zero_block_entrywise=zb_ok,
                   rank_NK_inside=ranks, all_deficient=all(r < F.m for r in ranks))
        # generic M
        phi = rlib.generic_phi(F.X, F.n, rng)
        rec["rank_generic_M"] = gf.rank(rlib.meet_matrix(F, phi, rlib.alt_rand(F.n, rng)))
        # N1+: K = X - P + dummy
        good = []
        for P in sorted(F.Tset, key=sorted):
            M, *_ = NK(F, [p for p in F.X if p not in P], 1, reps=2)
            if gf.rank(M) == F.m:
                good.append(sorted(P))
        rec["N1plus_good_pairs"] = good
        out.append(rec)
        log.write(json.dumps(rec) + "\n"); log.flush()
    S["cex"] = out

# ------------------------------------------------------------ B: perfect-matching samples, N1 inside vs dummy
if part == "pmN1":
    st = dict(fams=0, all_inside_deficient=0, dummy_fixes=0, positive_excess_some_x=0)
    for fn in sorted(os.listdir(rlib.CB + "/d/logs")):
        if not (fn.startswith("pm_") and fn.endswith(".jsonl")):
            continue
        recs = rlib.load_jsonl("d/logs/" + fn)
        for r in rng.sample(recs, min(12, len(recs))):
            name, F = rlib.mkfam(r)
            if F.m > 70 or time.time() - t0 > 160:
                continue
            st["fams"] += 1
            defic = True; pos_exc = False
            for x in F.X:
                v = partner(F, x)
                e = sum(1 for i in range(F.m) if v in F.T[i]) - sum(1 for i in range(F.m) if F.Y[i] == set(F.X) - {v})
                pos_exc |= e > 0
                if e <= 0:
                    M, *_ = NK(F, [p for p in F.X if p != x], 0, reps=2)
                    if gf.rank(M) == F.m:
                        defic = False
            st["all_inside_deficient"] += defic
            st["positive_excess_some_x"] += pos_exc
            for P in F.Tset:
                M, *_ = NK(F, [p for p in F.X if p not in P], 1, reps=1)
                if gf.rank(M) == F.m:
                    st["dummy_fixes"] += 1
                    break
    S["pmN1"] = st

# ------------------------------------------------------------ C: Proposition Q on |X| = n+1, U = X
if part == "propQ":
    st = dict(fams=0, fams_hyp=0, xs_hyp=0, offsupport_fail=0, entry_fail=0, entries=0, vZ_fail=0,
              spec_det_zero=0, full_det_zero=0, cert_fams=0)
    files = [fn for fn in sorted(os.listdir(rlib.CB + "/d/logs")) if fn.startswith("np1_") and fn.endswith(".jsonl")]
    for fn in files:
        recs = rlib.load_jsonl("d/logs/" + fn)
        for r in rng.sample(recs, min(25, len(recs))):
            if time.time() - t0 > 160:
                st["timeout"] = True; break
            name, F = rlib.mkfam(r)
            if F.m > 45 or len(F.X) != F.n + 1 or F.U != set(F.X):
                continue
            st["fams"] += 1
            Tn = {p: set() for p in F.X}
            for T in F.Tset:
                p, q = sorted(T); Tn[p].add(q); Tn[q].add(p)
            famok = False
            for x in F.X:
                Ix = [i for i in range(F.m) if x in F.T[i]]
                Zx = set()
                for i in Ix:
                    for j in Ix:
                        if i != j:
                            Wl = F.A[i] & F.B[j]
                            if len(Wl) == 2:
                                Zx |= Wl - {x}
                if any(v in Zx for v in Tn[x]):
                    st["vZ_fail"] += 1
                hyp = all(any(s != x and s not in Zx for s in Tn[v]) for v in Tn[x])
                if not hyp:
                    continue
                st["xs_hyp"] += 1
                K = [p for p in F.X if p != x]
                M, phi, Fm, coord, lamv = NK(F, K, 0)
                # off-support: nonzero only on diagonal and arcs with x in W
                for i in range(F.m):
                    for j in range(F.m):
                        if i != j and M[i, j] and not (len(F.A[i] & F.B[j]) <= 2 and x in F.A[i] & F.B[j]):
                            st["offsupport_fail"] += 1
                # entry formula in I_x block
                p = phi[x]
                def qv(w):
                    s = 0
                    for c, val in lamv.items():
                        if w in c:
                            o = next(iter(c - {w}))
                            s ^= gf.mul(val, int(p[coord[o]]))
                    return s
                for i in Ix:
                    for j in Ix:
                        Wl = F.A[i] & F.B[j]
                        if i == j:
                            v = next(iter(F.T[i] - {x})); r_ = next(iter(set(F.X) - F.Y[i]))
                            exp = gf.mul(qv(v), int(p[coord[r_]]))
                        elif len(Wl) == 2:
                            w = next(iter(Wl - {x})); r_ = next(iter(set(F.X) - (F.A[i] | F.B[j])))
                            exp = gf.mul(qv(w), int(p[coord[r_]]))
                        else:
                            exp = 0
                        st["entries"] += 1
                        if int(M[i, j]) != exp:
                            st["entry_fail"] += 1
                # specialised block determinant
                zc = {c for c in F.Tset if c & Zx}
                Ms, *_ = NK(F, K, 0, zero_classes=zc)
                if Ix and gf.det(Ms[np.ix_(Ix, Ix)]) == 0:
                    st["spec_det_zero"] += 1
                if gf.det(M) == 0:
                    st["full_det_zero"] += 1
                famok = True
            st["fams_hyp"] += famok
    S["propQ"] = st

# ------------------------------------------------------------ D: Corollary D2
def d2_hyp(F):
    edges = [(i, j) for (i, j) in rlib.arcs(F) if (F.A[i] & F.B[j]) <= F.U]
    return edges


def d2_cert(F, edges):
    # topological order
    indeg = {i: 0 for i in range(F.m)}
    adj = {i: [] for i in range(F.m)}
    for i, j in edges:
        adj[i].append(j); indeg[j] += 1
    st_ = [i for i in range(F.m) if indeg[i] == 0]
    order = []
    while st_:
        u = st_.pop(); order.append(u)
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                st_.append(v)
    if len(order) < F.m:
        return None
    pos = {it: k for k, it in enumerate(order)}
    phib = {x: (gf.rndvec(2, rng) if x in F.U else np.zeros(2, dtype=np.int64)) for x in F.X}
    req = cert.zero_pairs(F, pos)
    ok, why = cert.check_abc(F, phib, 2, req)
    if not ok:
        return ("abc_fail", why)
    tri, dg, M = cert.end_to_end(F, phib, 2, pos, rng)
    return ("ok" if tri and dg else "e2e_fail", gf.rank(M))


if part == "D2":
    st = dict(fams=0, hyp=0, bound_viol=0, cert_ok=0, cert_fail=0, max_ratio=0.0)
    pool = [rlib.mkfam(r) for r in rlib.stored()]
    for fn in sorted(os.listdir(rlib.CB + "/d/logs")):
        if (fn.startswith("hard_") or fn.startswith("np1_")) and fn.endswith(".jsonl"):
            pool += [rlib.mkfam(r) for r in rlib.load_jsonl("d/logs/" + fn, limit=150)]
    for t in range(1500):
        a = rng.choice([3, 4, 4, 5]); b = a + rng.choice([0, 1, 2]); n = a + b - 2
        pool.append((f"rand{t}", rlib.random_valid(a, b, n + rng.choice([1, 2, 3, 4]), rng, tries=300, maxm=25)))
    for name, F in pool:
        if F.m < 1 or time.time() - t0 > 165:
            continue
        st["fams"] += 1
        edges = d2_hyp(F)
        indeg = {}
        # acyclic?
        adj = {i: [j for (i2, j) in edges if i2 == i] for i in range(F.m)}
        color = {}
        def dfs(u):
            color[u] = 1
            for v in adj[u]:
                if color.get(v) == 1 or (v not in color and dfs(v)):
                    return True
            color[u] = 2
            return False
        if any(dfs(u) for u in range(F.m) if u not in color):
            continue
        st["hyp"] += 1
        bound = comb(F.n - 2, F.a - 2)
        st["max_ratio"] = max(st["max_ratio"], F.m / bound)
        if F.m > bound:
            st["bound_viol"] += 1
            log.write(json.dumps(dict(viol=name, fam=F.items())) + "\n")
        if F.m <= 40:
            r = d2_cert(F, edges)
            if r and r[0] == "ok":
                st["cert_ok"] += 1
            else:
                st["cert_fail"] += 1
                log.write(json.dumps(dict(certfail=name, r=str(r))) + "\n")
    S["D2"] = st

S["secs"] = round(time.time() - t0)
print(part, json.dumps(S))
log.write(json.dumps(dict(summary=S)) + "\n")
