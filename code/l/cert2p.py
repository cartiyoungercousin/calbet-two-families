"""Agent L: the multi-pivot 'full-kill' certificate (Theorem L2 in CALBET_L.md), any excess e.

For an n-set K, O = X \\ K, F supported on T_K (random g), phi = [I | P]:
  J   = items with A_i & O != 0 and B_i & O != 0   (every support cycle lies in J; Lemma L1)
  Z_z = {u in K : A_i & B_j = {z,u} for some arc i -> j inside J}      (z in O)
  p_z = generic vector of null(G_K[Z_z, :])  =>  q_z = G_K p_z vanishes on Z_z,
so every arc of J whose label meets O in one point is killed.  The remaining arcs of J have labels
{z,z'} inside O; if they are acyclic (always for e = 2) the J-block is triangular, and det N_K != 0
iff all J-diagonal entries are nonzero at that point.  We evaluate exactly and also verify the
triangular structure literally.
"""
import sys, json, random, warnings
warnings.filterwarnings("ignore")
import numpy as np
from llib import *


def nullspace_gf(Mat, ncols):
    """basis of {x : Mat x = 0} over GF(2^16) (numpy int64 in, list of numpy vectors out)."""
    M = [list(map(int, r)) for r in Mat]
    nr = len(M)
    piv = []; rk = 0
    for c in range(ncols):
        p = None
        for r in range(rk, nr):
            if M[r][c]:
                p = r; break
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        ip = ginv(M[rk][c])
        M[rk] = [gmul(ip, v) for v in M[rk]]
        for r in range(nr):
            if r != rk and M[r][c]:
                f = M[r][c]
                M[r] = [M[r][k] ^ gmul(f, M[rk][k]) for k in range(ncols)]
        piv.append(c); rk += 1
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for fc in free:
        x = [0] * ncols; x[fc] = 1
        for i, pcol in enumerate(piv):
            x[pcol] = M[i][fc]
        basis.append(np.array(x, dtype=np.int64))
    return basis


def Jset(fam, O):
    Om = bm(O)
    return [i for i, (A, B) in enumerate(fam.items) if (A & Om) and (B & Om)]


def zsets(fam, O, J):
    Om = bm(O)
    Z = {z: set() for z in O}
    pairarcs = []
    for i in J:
        Ai = fam.items[i][0]
        for j in J:
            if i == j:
                continue
            W = Ai & fam.items[j][1]
            if pc(W) != 2:
                continue
            WO = W & Om
            if pc(WO) == 1:
                z = el(WO)[0]; u = el(W & ~Om)[0]
                Z[z].add(u)
            elif pc(WO) == 2:
                pairarcs.append((i, j))
    return Z, pairarcs


def fullkill(fam, K, rng, tries=2):
    """returns (status, detail).  status in {'cert', 'diagzero', 'cyclic', 'noJ'}"""
    O = [x for x in fam.X if not (K >> x) & 1]
    J = Jset(fam, O)
    Z, pairarcs = zsets(fam, O, J)
    adj = {i: [] for i in J}
    for i, j in pairarcs:
        adj[i].append(j)
    idx = {v: t for t, v in enumerate(J)}
    comps = sccs(len(J), [[idx[w] for w in adj[v]] for v in J])
    if any(len(c) > 1 for c in comps):
        return "cyclic", None
    Kl = el(K); pos = {u: t for t, u in enumerate(Kl)}; n = fam.n
    for _ in range(tries):
        sup = TK_support(fam, K, pos)
        GK = rand_alt(n, rng, sup)
        P = {}
        for z in O:
            rows = [pos[u] for u in sorted(Z[z])]
            if rows:
                basis = nullspace_gf(GK[rows, :], n)
            else:
                basis = [np.eye(n, dtype=np.int64)[k] for k in range(n)]
            v = np.zeros(n, dtype=np.int64)
            for bvec in basis:
                c = rnd(rng)
                v ^= np.array([gmul(c, int(x)) for x in bvec], dtype=np.int64)
            P[z] = [int(x) for x in v]
        phi, V, pos2, O2 = phi_K(fam, K, rng, P=P)
        M = M_of(fam, phi, GK, V)
        MJ = M[np.ix_(J, J)] if J else np.zeros((0, 0), dtype=np.int64)
        # literal structure check: off-diagonal support of the J-block acyclic
        sup_adj = [[t for t in range(len(J)) if t != s and MJ[s, t] != 0] for s in range(len(J))]
        cyc = any(len(c) > 1 for c in sccs(len(J), sup_adj))
        diag_ok = all(MJ[s, s] != 0 for s in range(len(J)))
        if cyc:
            return "BUG_cycle", None
        if diag_ok:
            d = gdet(MJ)
            assert d != 0, "triangular J-block with nonzero diagonal but det 0?"
            return "cert", {"J": len(J), "Z": {int(z): len(Z[z]) for z in O}}
    return "diagzero", {"J": len(J)}


def run_file(path, limit=None, tag=None):
    from collections import Counter
    out = Counter()
    rng = random.Random(7)
    rows = []
    for ln, line in enumerate(open(path)):
        if limit and ln >= limit:
            break
        r = json.loads(line)
        if tag and r.get("tag") != tag:
            continue
        items = [(bm(A), bm(B)) for A, B in r["items"]]
        fam = Fam(items)
        res = Counter()
        anyc = False
        for K, O in nsets(fam):
            st, det_ = fullkill(fam, K, rng)
            res[st] += 1
            anyc |= st == "cert"
        out[("family_certified", anyc)] += 1
        rows.append((fam.m, dict(res), anyc))
    return out, rows


if __name__ == "__main__":
    for p in sys.argv[1:]:
        o, rows = run_file(p)
        print(p, dict(o), flush=True)


def generic_support(fam, K, rng, draws=2):
    """support digraph of N_K at random points (union over draws)"""
    sup = None
    for _ in range(draws):
        phi, V, pos, O = phi_K(fam, K, rng)
        F = rand_alt(fam.n, rng, TK_support(fam, K, pos))
        M = M_of(fam, phi, F, V)
        s = (M != 0)
        sup = s if sup is None else (sup | s)
    return sup


def blockkill(fam, K, rng, orders=4):
    """SCC-wise 'minimal kill' certificate (Theorem L2, block form).  Returns (ok, nblocks, nfailed)."""
    O = [x for x in fam.X if not (K >> x) & 1]
    Om = bm(O)
    sup = generic_support(fam, K, rng)
    m = fam.m
    adj = [[j for j in range(m) if j != i and sup[i, j]] for i in range(m)]
    allc = sccs(m, adj)
    # singleton SCCs: their factor is the diagonal entry, which must be generically nonzero
    if any(len(c) == 1 and not sup[c[0], c[0]] for c in allc):
        return False, -1, -1
    comps = [c for c in allc if len(c) > 1]
    Kl = el(K); pos = {u: t for t, u in enumerate(Kl)}; n = fam.n
    nfail = 0
    for C in comps:
        Cs = set(C)
        lab = {}   # arc -> label key (z,u) or ('pair',)
        for i in C:
            for j in adj[i]:
                if j in Cs:
                    W = fam.items[i][0] & fam.items[j][1]
                    WO = W & Om
                    if pc(WO) == 1:
                        lab[(i, j)] = (el(WO)[0], el(W & ~Om)[0])
                    else:
                        lab[(i, j)] = ("pair", W)
        labels = sorted(set(v for v in lab.values() if v[0] != "pair"))
        idx = {v: t for t, v in enumerate(C)}

        def acyc(kill):
            ad = [[] for _ in C]
            for (i, j), L in lab.items():
                if L in kill:
                    continue
                ad[idx[i]].append(idx[j])
            return all(len(c) == 1 for c in sccs(len(C), ad))
        if not acyc(set(labels)):
            nfail += 1
            continue
        okC = False
        for t in range(orders):
            kill = set(labels)
            order = labels[:]
            rng.shuffle(order)
            if t > 0:
                for L in order:
                    kill.discard(L)
                    if not acyc(kill):
                        kill.add(L)
            GK = rand_alt(n, rng, TK_support(fam, K, pos))
            P = {}
            for z in O:
                rows = [pos[u] for (zz, u) in kill if zz == z]
                basis = nullspace_gf(GK[rows, :], n) if rows else [np.eye(n, dtype=np.int64)[k] for k in range(n)]
                v = np.zeros(n, dtype=np.int64)
                for bvec in basis:
                    c = rnd(rng)
                    v ^= np.array([gmul(c, int(x)) for x in bvec], dtype=np.int64)
                P[z] = [int(x) for x in v]
            phi, V, _, _ = phi_K(fam, K, rng, P=P)
            M = M_of(fam, phi, GK, V)
            if gdet(M[np.ix_(C, C)]) != 0:
                okC = True
                break
        if not okC:
            nfail += 1
    return nfail == 0, len(comps), nfail


def run_file2(path, tag=None, limit=None):
    from collections import Counter
    rng = random.Random(11)
    out = Counter(); rows = []
    for ln, line in enumerate(open(path)):
        if limit and ln >= limit:
            break
        r = json.loads(line)
        if tag and r.get("tag") != tag:
            continue
        fam = Fam([(bm(A), bm(B)) for A, B in r["items"]])
        best = None
        for K, O in nsets(fam):
            ok, nb, nf = blockkill(fam, K, rng)
            if ok:
                best = (list(O), nb); break
        out[best is not None] += 1
        rows.append({"m": fam.m, "cert": best})
    return out, rows
