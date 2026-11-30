"""Item 2: Proposition E. (i) Grassmann-Cayley A-side = B-side; (ii) (E2) <=> (b#) for generic rho;
(iii) end-to-end Prop E with free test sets Z_j; (iv) B-side variant with mixed sides."""
import json, random, sys, time, itertools
import numpy as np
import gf, rlib, cert

rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
log = open("logs/t2_propE.jsonl", "w")
S = {}


def W(*a):
    log.write(json.dumps(a[0]) + "\n"); log.flush()


# (i) Grassmann-Cayley: sum_Q F(Q)[A\Q, B] == sum_R F(R)[A, B\R], with shared vectors
gc_bad = 0
for t in range(300):
    a = rng.randrange(2, 6); b = rng.randrange(2, 6); n = a + b - 2
    vecs = [gf.rndvec(n, rng) for _ in range(a + b)]
    share = rng.randrange(0, 3) if t % 3 else 0
    Av = vecs[:a]
    Bv = vecs[a:a + b]
    for s in range(min(share, a, b)):
        Bv[s] = Av[s]
    Fm = rlib.alt_rand(n, rng)
    lhs = 0
    for Qp in itertools.combinations(range(a), 2):
        rest = [Av[k] for k in range(a) if k not in Qp]
        fq = rlib.form(Fm, Av[Qp[0]], Av[Qp[1]])
        lhs ^= gf.mul(fq, gf.det(np.array(rest + Bv).T))
    rhs = 0
    for Rp in itertools.combinations(range(b), 2):
        rest = [Bv[k] for k in range(b) if k not in Rp]
        fr = rlib.form(Fm, Bv[Rp[0]], Bv[Rp[1]])
        rhs ^= gf.mul(fr, gf.det(np.array(Av + rest).T))
    gc_bad += (lhs != rhs)
S["gc_tests"] = 300; S["gc_bad"] = gc_bad


# (ii) (E2) with Z=B, phi=(phib, rho generic)  <=>  (b#)
def rk(vs):
    return gf.rank(np.array(vs, dtype=np.int64)) if vs else 0


eq_bad = 0; eq_tests = 0; alt2_only = 0
for t in range(400):
    a = rng.randrange(3, 6); b = a + rng.randrange(0, 3); n = a + b - 2
    d = rng.choice([x for x in range(0, n + 1, 2)])
    pts = list(range(n + 3))
    # low-rank phib: points in a random subspace configuration
    basis = [gf.rndvec(d, rng) for _ in range(rng.randrange(0, d + 1))] if d else []
    phib = {}
    for x in pts:
        if not basis or rng.random() < 0.25:
            phib[x] = np.zeros(d, dtype=np.int64)
        else:
            k = rng.randrange(1, len(basis) + 1)
            v = np.zeros(d, dtype=np.int64)
            for bvec in rng.sample(basis, k):
                v ^= gf.vmul(bvec, gf.rnd(rng))
            phib[x] = v
    sel = rng.sample(pts, n)
    Tj = set(sel[:2]); Sj = set(sel[2:a]); Cj = set(sel[a:])
    Bj = Tj | Cj; Yj = Tj | Sj | Cj
    rho = {x: gf.rndvec(n - d, rng) for x in pts}
    phi = {x: np.concatenate([phib[x], rho[x]]) for x in pts}
    E2 = rk([phi[x] for x in sorted(Yj)]) == (a - 2) + rk([phi[x] for x in sorted(Bj)])
    rY = rk([phib[x] for x in sorted(Yj)]) if d else 0
    rB = rk([phib[x] for x in sorted(Bj)]) if d else 0
    bsharp = (rY == d) or (rY == rB + a - 2)
    if bsharp and rY != d:
        alt2_only += 1
    # rank formula
    for Zs in (Bj, Yj):
        r = rk([phi[x] for x in sorted(Zs)])
        rb = rk([phib[x] for x in sorted(Zs)]) if d else 0
        if r != min(len(Zs), rb + n - d):
            eq_bad += 1
    eq_tests += 1
    eq_bad += (E2 != bsharp)
S["bsharp_tests"] = eq_tests; S["bsharp_bad"] = eq_bad; S["bsharp_second_alt_only"] = alt2_only


# (iii)/(iv) end-to-end Prop E
def lam(phi, Zj, Sj, n, b):
    """basis of span phi(Z_j) extended randomly to dim b; returns wedge in Lambda^b and the direct-sum check."""
    vs = [phi[x] for x in sorted(Zj)]
    R, piv = gf.rref(np.array(vs, dtype=np.int64))
    basis = [R[k] for k in range(len(piv))]
    if len(basis) > b:
        return None, False
    while len(basis) < b:
        basis.append(gf.rndvec(n, rng))
    full = rk(basis + [phi[x] for x in sorted(Sj)]) == n
    return rlib.wedge_many(basis, n), full


def propE_run(F, sides_mode, tries=20):
    n, a, b = F.n, F.a, F.b
    X = F.X
    for t in range(tries):
        # free test sets: Z_j contains T_j, misses S_j, any subset of the rest (or B_j)
        Z = []
        for j in range(F.m):
            if sides_mode == 'free':
                rest = [x for x in X if x not in F.A[j]]
                k = rng.randrange(0, min(len(rest), b) + 1)
                Z.append(frozenset(F.T[j] | set(rng.sample(rest, k))))
            else:
                Z.append(F.B[j])
        order = cert.greedy_order(F, rng, noise=0.5 + t) if t % 2 == 0 else rng.sample(range(F.m), F.m)
        pos = {it: k for k, it in enumerate(order)}
        sides = None
        if sides_mode == 'mixed':
            sides = {(i, j): rng.choice('AB') for i in range(F.m) for j in range(F.m) if i != j}
        req = cert.zero_pairs(F, pos, Z, sides)
        if req & F.Tset:
            continue
        maxd = n if n % 2 == 0 else n - 1
        for d in range(maxd, 1, -2):
            forced = set()
            for (i, j) in [(i, j) for i in range(F.m) for j in range(F.m) if i != j and pos[j] < pos[i]]:
                Wl = F.A[i] & Z[j]
                if len(Wl) == 1:
                    forced |= Wl
            if forced & F.U:
                break
            phib = cert.place(X, req, d, forced, rng, first=sorted(F.U))
            # (E1)
            if any(cert.omega(phib[min(T)], phib[max(T)], d) == 0 for T in F.Tset):
                continue
            if any(cert.omega(phib[min(Qp)], phib[max(Qp)], d) != 0 for Qp in req):
                continue
            phi = {x: np.concatenate([phib[x], gf.rndvec(n - d, rng)]) for x in X}
            # (E2)
            okE2 = all(rk([phi[x] for x in sorted(F.S[j] | Z[j])]) == (a - 2) + rk([phi[x] for x in sorted(Z[j])])
                       for j in range(F.m))
            if not okE2:
                continue
            if sides_mode == 'mixed' and not all(rk([phi[x] for x in sorted(F.B[j])]) == b for j in range(F.m)):
                continue
            Fm = np.zeros((n, n), dtype=np.int64)
            for k in range(0, d, 2):
                Fm[k, k + 1] = Fm[k + 1, k] = 1
            C = rlib.cvecs(F.A, phi, Fm, n)
            lams = []
            okds = True
            for j in range(F.m):
                if sides_mode == 'mixed':
                    lj = rlib.wedge_many([phi[x] for x in sorted(F.B[j])], n); full = True
                else:
                    lj, full = lam(phi, Z[j], F.S[j], n, b)
                if lj is None or not full:
                    okds = False
                lams.append(lj)
            if not okds:
                return dict(status="direct_sum_fail")
            P = np.array([[rlib.pair(C[i], lams[j], n, a - 2) for j in range(F.m)] for i in range(F.m)])
            tri = all(P[i, j] == 0 for i in range(F.m) for j in range(F.m) if pos[j] < pos[i])
            dg = all(P[i, i] != 0 for i in range(F.m))
            crank = gf.rank(np.array(C))
            bonly = 0
            if sides_mode == 'mixed':
                for i in range(F.m):
                    for j in range(F.m):
                        if i != j and pos[j] < pos[i] and sides[(i, j)] == 'B':
                            Wl = F.A[i] & F.B[j]
                            if len(Wl) <= 2 and any(cert.omega(phib[p], phib[q], d) != 0
                                                    for p, q in itertools.combinations(sorted(F.A[i]), 2) if Wl <= {p, q}):
                                bonly += 1
            return dict(status="cert", tri=tri, diag=dg, crank=crank, m=F.m, d=d, bonly=bonly,
                        Zfree=sum(1 for j in range(F.m) if Z[j] != F.B[j]))
    return dict(status="none")


t0 = time.time()
for mode in ("free", "mixed"):
    cnt = dict(cert=0, none=0, bad=0, dsfail=0, nonB=0)
    for t in range(220):
        a = rng.choice([3, 4, 4, 5]); b = a + rng.choice([0, 1, 2]); n = a + b - 2
        N = n + rng.choice([0, 1, 2, 3])
        F = rlib.random_valid(a, b, N, rng, tries=500, maxm=18)
        if F.m < 2:
            continue
        r = propE_run(F, mode)
        r.update(mode=mode, a=a, b=b, N=N)
        W(r)
        if r["status"] == "cert":
            cnt["cert"] += 1
            cnt["nonB"] += (r["Zfree"] > 0)
            cnt["bonly_arcs"] = cnt.get("bonly_arcs", 0) + r["bonly"]
            if not (r["tri"] and r["diag"] and r["crank"] == r["m"]):
                cnt["bad"] += 1
        elif r["status"] == "direct_sum_fail":
            cnt["dsfail"] += 1
        else:
            cnt["none"] += 1
    S["propE_" + mode] = cnt
S["secs"] = round(time.time() - t0)
print(json.dumps(S))
W(dict(summary=S))
