"""Item 5: perfect-matching Tutte construction (Theorem E-PM), end to end, plus the exception family."""
import json, random, sys, time, itertools, os
import numpy as np
import gf, rlib, cert

rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 4)
which = sys.argv[1] if len(sys.argv) > 1 else "sample"
log = open(f"logs/t5_pm_{which}.jsonl", "w")


def is_pm_family(F):
    if len(F.X) != F.n + 1:
        return False
    Ts = list(F.Tset)
    pts = [p for T in Ts for p in T]
    return len(pts) == len(set(pts)) == len(F.X)


def perfect_matchings(pts, forbid):
    if not pts:
        yield []
        return
    x = pts[0]
    for k in range(1, len(pts)):
        y = pts[k]
        e = frozenset((x, y))
        if e in forbid:
            continue
        rest = pts[1:k] + pts[k + 1:]
        for mm in perfect_matchings(rest, forbid):
            yield [e] + mm


def topo(m, edges):
    indeg = {i: 0 for i in range(m)}
    adj = {i: [] for i in range(m)}
    for i, j in edges:
        adj[i].append(j); indeg[j] += 1
    st = [i for i in range(m) if indeg[i] == 0]
    out = []
    while st:
        u = st.pop(rng.randrange(len(st)))
        out.append(u)
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                st.append(v)
    return out if len(out) == m else None


def mu_arcs(F, mu):
    mus = set(mu)
    return [(i, j) for (i, j) in rlib.arcs(F) if (F.A[i] & F.B[j]) in mus]


def balanced_tutte(F, mu, balance=True):
    X = F.X
    ix = {x: k for k, x in enumerate(X)}
    N = len(X)
    w = {}
    for e in list(F.Tset) + list(mu):
        w[e] = gf.rnd(rng)
    # cycles of T cup mu
    partnerT = {}
    for T in F.Tset:
        p, q = sorted(T); partnerT[p] = q; partnerT[q] = p
    partnerM = {}
    for e in mu:
        p, q = sorted(e); partnerM[p] = q; partnerM[q] = p
    seen = set()
    ncyc = 0
    for s in X:
        if s in seen:
            continue
        ncyc += 1
        cyc = [s]; seen.add(s)
        cur = s; useT = True
        while True:
            nxt = partnerT[cur] if useT else partnerM[cur]
            useT = not useT
            if nxt == s:
                break
            cyc.append(nxt); seen.add(nxt); cur = nxt
        L = len(cyc)
        Te = [frozenset((cyc[k], cyc[(k + 1) % L])) for k in range(0, L, 2)]
        Me = [frozenset((cyc[k], cyc[(k + 1) % L])) for k in range(1, L, 2)]
        if balance:
            pT = 1
            for e in Te: pT = gf.mul(pT, w[e])
            pM = 1
            for e in Me: pM = gf.mul(pM, w[e])
            w[Me[0]] = gf.mul(w[Me[0]], gf.mul(pT, gf.inv(pM)))
    G = np.zeros((N, N), dtype=np.int64)
    for e, val in w.items():
        p, q = sorted(e)
        G[ix[p], ix[q]] = G[ix[q], ix[p]] = val
    return G, ncyc, ix


def construct(F, mu, balance=True):
    G, ncyc, ix = balanced_tutte(F, mu, balance)
    r = gf.rank(G)
    K = gf.nullspace(G)
    support_all = all(K[:, k].any() for k in range(len(F.X))) if K.shape[0] else False
    Psi = cert_symp(G)
    d = Psi.shape[0]
    J = rlib.Jmat(d)
    okfac = (gf.matmul(gf.matmul(Psi.T, J), Psi) == G).all()
    phib = {x: Psi[:, ix[x]].copy() for x in F.X}
    order = topo(F.m, mu_arcs(F, mu))
    pos = {it: k for k, it in enumerate(order)}
    req = cert.zero_pairs(F, pos)
    okabc, why = cert.check_abc(F, phib, d, req) if d <= F.n else (False, 'd>n')
    res = dict(rank=r, expected_rank=len(F.X) - 2 * ncyc, ncyc=ncyc, kernel_support_all=support_all,
               factor_ok=bool(okfac), d=d, abc=okabc, why=why)
    if okabc:
        tri, dg, M = cert.end_to_end(F, phib, d, pos, rng)
        res.update(tri=tri, diag=dg, full=gf.rank(M) == F.m)
    return res


def cert_symp(G):
    return rlib.symplectic_factor(G)


def families():
    if which == "sample":
        for fn in sorted(os.listdir(rlib.CB + "/d/logs")):
            if fn.startswith("pm_") and fn.endswith(".jsonl"):
                recs = rlib.load_jsonl("d/logs/" + fn)
                for rec in rng.sample(recs, min(len(recs), 40)):
                    yield rlib.mkfam(rec)
        for rec in rlib.load_json("d/data/n1_counterexamples.json"):
            yield rlib.mkfam(rec)
    elif which == "exception":
        for rec in rlib.load_json("e/data/pm_no_disjoint_mu.json"):
            yield rlib.mkfam(rec)


S = dict(fams=0, notpm=0, invalid=0, good_disjoint=0, none_disjoint=0, constr_ok=0, constr_fail=0,
         rank_formula_fail=0, kernel_fail=0, factor_fail=0, unbalanced_control_d_gt_n=0, unbalanced_tested=0)
t0 = time.time()
for name, F in families():
    if time.time() - t0 > 165:
        S["timeout"] = True
        break
    S["fams"] += 1
    if not rlib.valid_literal(F):
        S["invalid"] += 1; continue
    if not is_pm_family(F):
        S["notpm"] += 1; continue
    found = None
    nmu = 0; ngood_shared = 0
    for mu in perfect_matchings(F.X, set(F.Tset)):
        nmu += 1
        if topo(F.m, mu_arcs(F, mu)) is not None:
            found = mu
            break
    rec = dict(name=name, m=F.m, a=F.a, b=F.b, X=len(F.X))
    if found is None:
        S["none_disjoint"] += 1
        rec["disjoint_mu"] = False
        # D's form: any perfect matching mu != calT (shared edges allowed) with acyclic labelled arcs
        cnt_any = 0; cnt_all = 0
        for mu in perfect_matchings(F.X, set()):
            if set(mu) == F.Tset:
                continue
            cnt_all += 1
            if topo(F.m, mu_arcs(F, mu)) is not None:
                cnt_any += 1
        rec.update(n_mu_disjoint=nmu, n_mu_other=cnt_all, n_good_shared=cnt_any)
        # try own generic Proposition 4 search
        r = cert.solve_prop4(F, rng, tries=60)
        rec["own_prop4_solver"] = bool(r)
        if r:
            tri, dg, M = cert.end_to_end(F, r["phib"], r["d"], r["pos"], rng)
            rec.update(own_tri=tri, own_diag=dg, own_d=r["d"])
    else:
        S["good_disjoint"] += 1
        res = construct(F, found)
        rec.update(res)
        if res["rank"] != res["expected_rank"]:
            S["rank_formula_fail"] += 1
        if not res["kernel_support_all"]:
            S["kernel_fail"] += 1
        if not res["factor_ok"]:
            S["factor_fail"] += 1
        if res["abc"] and res.get("tri") and res.get("diag") and res.get("full"):
            S["constr_ok"] += 1
        else:
            S["constr_fail"] += 1
        if S["unbalanced_tested"] < 30:
            S["unbalanced_tested"] += 1
            G, _, _ = balanced_tutte(F, found, balance=False)
            if gf.rank(G) > F.n:
                S["unbalanced_control_d_gt_n"] += 1
    log.write(json.dumps(rec) + "\n"); log.flush()
S["secs"] = round(time.time() - t0)
print(which, json.dumps(S))
log.write(json.dumps(dict(summary=S)) + "\n")
