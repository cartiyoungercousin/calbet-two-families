"""Item 1: Theorem J3 (Criterion tau).  Own literal c-vectors c_i = iota_F phi(A_i) in
Lambda^{a-2}(k^K) (B-side: iota_F phi(B_i) in Lambda^{b-2}).
 (a) re-check every stored certificate (j/logs/crit_tau_cores.jsonl, data only);
 (b) random regime-alpha families (e = 2, 3): random tau, and whenever 'bad' is acyclic, check the
     literal coefficient matrix [c_i(S'_j)] (zero off 'bad', nonzero diagonal, full rank)."""
import random, sys, time, json
from itertools import combinations
from r4lib import *
from gen import graph_random, greedy_family
from jtools import regime_alpha_K


def cvec_matrix(fam, K, cols, side, rng):
    """literal matrix [c_i(S'_j)] at a random point (phi = id on K, p generic, F on T_K)."""
    Ks = sorted(K)
    idx = {k: r for r, k in enumerate(Ks)}
    phi, F, g, p = NK_point(fam, K, rng)
    n = fam.n
    out = []
    for i in range(fam.m):
        Z = sorted(fam.items[i][0] if side == "A" else fam.items[i][1])
        h = len(Z)
        cache = {}
        def coef(L):
            L = tuple(sorted(L))
            if L not in cache:
                cache[L] = det([[phi[z][idx[l]] for z in Z] for l in L])
            return cache[L]
        row = []
        for Sp in cols:
            Sp = frozenset(Sp)
            s = 0
            comp = [k for k in Ks if k not in Sp]
            for u, w in combinations(comp, 2):
                fv = F[idx[u]][idx[w]]
                if fv:
                    c = coef(Sp | {u, w})
                    if c:
                        s ^= mul(fv, c)
            row.append(s)
        out.append(row)
    return out


def bad_digraph(fam, K, cols, side):
    Kset = set(K)
    arcs = {i: [] for i in range(fam.m)}
    for j, Sp in enumerate(cols):
        Sp = frozenset(Sp)
        for i in range(fam.m):
            if i == j:
                continue
            Z = (fam.items[i][0] if side == "A" else fam.items[i][1]) & Kset
            for P in fam.Tset:
                if P <= Kset and not (P & Sp) and Z <= (Sp | P):
                    arcs[i].append(j)
                    break
    return arcs


def check_cert(fam, K, cols, side, rng):
    Kset = set(K)
    O = set(fam.X) - Kset
    # shape of the certificate
    for j, Sp in enumerate(cols):
        Sp = frozenset(Sp)
        Sj = fam.S[j] if side == "A" else fam.C[j]
        Zj = fam.items[j][0] if side == "A" else fam.items[j][1]
        tau = Sp - (Sj & Kset)
        if not (Sj & Kset) <= Sp or (tau & Zj) or len(tau) != len(Sj & O) or len(Sp) != len(Sj):
            return "shape"
    arcs = bad_digraph(fam, K, cols, side)
    if not acyclic(list(range(fam.m)), arcs):
        return "cyclic"
    Mx = cvec_matrix(fam, K, cols, side, rng)
    for i in range(fam.m):
        if Mx[i][i] == 0:
            Mx = cvec_matrix(fam, K, cols, side, rng)
            break
    for i in range(fam.m):
        if Mx[i][i] == 0:
            return "zero-diag"
        for j in range(fam.m):
            if i != j and Mx[i][j] and j not in arcs[i]:
                return "nonzero-off-bad"
    if rank(Mx) != fam.m:
        return "rank"
    return "ok"


if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 120
    t0 = time.time()
    cores = {tag: (nm, fam) for tag, nm, fam in load_cores()}
    res = {}
    names_ok = 0
    with open("../j/logs/crit_tau_cores.jsonl") as fh:
        for line in fh:
            d = json.loads(line)
            if not d["ok"]:
                continue
            tag = d["name"].split(":")[0][1:]
            nm, fam = cores[tag]
            names_ok += d["name"].split(":", 1)[1] == nm
            c = d["cert"]
            K = frozenset(c["K"])
            assert K >= fam.U and len(K) == fam.n
            r = check_cert(fam, K, c["Sp"], c["side"], rng)
            res[r] = res.get(r, 0) + 1
            if tag.startswith("sv") or "s102_12" in nm or "s300_15" in nm:
                print("  survivor-type certificate", tag, nm, c["side"], r)
    print("stored J3 certificates:", res, "name matches", names_ok)
    # random
    st = dict(fams=0, tries=0, acyclic=0, ok=0, ok_big_withJ=0, fail={})
    cfgs = [(3, 3, 2), (3, 4, 2), (4, 4, 2), (4, 4, 3), (4, 5, 2), (5, 5, 2), (5, 5, 3), (4, 6, 2)]
    k = 0
    while time.time() - t0 < budget:
        a, b, e = cfgs[k % len(cfgs)]
        k += 1
        n = a + b - 2
        N = n + e
        U = rng.sample(range(n), rng.choice([n, n - 1, n - 2]))
        Tg = graph_random(U, rng, "pm" if len(U) % 2 == 0 and rng.random() < .5 else "random")
        fam = greedy_family(a, b, N, U, Tg, rng, tries=rng.choice([100, 300, 800]))
        if fam is None or fam.N != N or fam.m < 6:
            continue
        st["fams"] += 1
        for K in regime_alpha_K(fam)[:2]:
            O = set(fam.X) - set(K)
            for side in "AB":
                for _ in range(6):
                    cols = []
                    for j in range(fam.m):
                        Sj = fam.S[j] if side == "A" else fam.C[j]
                        Zj = fam.items[j][0] if side == "A" else fam.items[j][1]
                        avail = [x for x in sorted(K) if x not in Zj]
                        t = rng.sample(avail, len(Sj & O))
                        cols.append(sorted((Sj & set(K)) | set(t)))
                    st["tries"] += 1
                    arcs = bad_digraph(fam, K, cols, side)
                    if not acyclic(list(range(fam.m)), arcs):
                        continue
                    st["acyclic"] += 1
                    r = check_cert(fam, K, cols, side, rng)
                    if r == "ok":
                        st["ok"] += 1
                        if fam.m >= 6 and any((fam.S[i] & O) and (fam.C[i] & O) for i in range(fam.m)):
                            st["ok_big_withJ"] += 1
                    else:
                        st["fail"][r] = st["fail"].get(r, 0) + 1
                        print("J3 FAIL", r, a, b, e, fam.items, sorted(K), side, cols, flush=True)
    print("random:", json.dumps(st))
    print("secs %.0f" % (time.time() - t0))
