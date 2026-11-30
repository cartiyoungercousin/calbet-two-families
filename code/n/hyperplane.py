"""Global-hyperplane certificate (external note "CALBET_GLOBAL_REDUCTION", Conjecture 8.1).

Setting: |X| = n+1, U = X, T-graph a perfect matching.  For pair weights lambda_P and a linear
form l with sum_x l_x = 1, put (char 2)
    h(u,w) = lambda_P (1 + l_u + l_w)            if {u,w} = P in T,
    h(u,w) = l_u lambda_{P(w)} + l_w lambda_{P(u)} otherwise.
h lies in the cycle space of K_X (row sums 0), so by Lemma V a nonzero det H(h) proves Lemma N,
where H_ii = h(T_i), H_ij = h(A_i & B_j) if |A_i & B_j| = 2, else 0.

For each family: up to S random points over GF(2^16) for D_F (the restricted certificate), and
as a control up to S random points of the full cycle space.  A nonzero value is an exact
certificate for that family; all-zero is evidence (Schwartz-Zippel: miss prob <= 2m/65535 per point).

Usage: py -3.14 hyperplane.py file.jsonl [limit] [S]
"""
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "referee4"))
from r4lib import Fam, det, mul, rnd, valid


def pm_structure(fam):
    if fam.N != fam.n + 1 or set(fam.X) != fam.U:
        return None
    pairs = sorted({tuple(sorted(t)) for t in fam.T})
    part = {}
    for p in pairs:
        for x in p:
            if x in part:
                return None
            part[x] = p
    if len(part) != fam.N:
        return None
    return pairs, part


def arcs(fam):
    lab = []
    for i in range(fam.m):
        for j in range(fam.m):
            if i != j:
                W = fam.W(i, j)
                if len(W) == 2:
                    lab.append((i, j, tuple(sorted(W))))
    return lab


def detH(fam, lab, h):
    m = fam.m
    M = [[0] * m for _ in range(m)]
    for i in range(m):
        M[i][i] = h[tuple(sorted(fam.T[i]))]
    for i, j, W in lab:
        M[i][j] = h[W]
    return det(M)


def h_hyper(X, pairs, part, rng):
    lam = {p: rnd(rng) for p in pairs}
    l = {x: rng.randrange(65536) for x in X[:-1]}
    s = 0
    for x in X[:-1]:
        s ^= l[x]
    l[X[-1]] = 1 ^ s                       # sum l = 1
    h = {}
    for ii, u in enumerate(X):
        for w in X[ii + 1:]:
            if part[u] == part[w]:
                h[(u, w)] = mul(lam[part[u]], 1 ^ l[u] ^ l[w])
            else:
                h[(u, w)] = mul(l[u], lam[part[w]]) ^ mul(l[w], lam[part[u]])
    return h


def h_cycle(X, rng):
    h = {}
    last = X[-1]
    rows = {x: 0 for x in X}
    for ii, u in enumerate(X[:-1]):
        for w in X[ii + 1:-1]:
            v = rnd(rng)
            h[(u, w)] = v
            rows[u] ^= v
            rows[w] ^= v
    for u in X[:-1]:
        h[(u, last)] = rows[u]
    return h


def check_cycle(X, h):
    for u in X:
        s = 0
        for w in X:
            if w != u:
                s ^= h[tuple(sorted((u, w)))]
        if s:
            return False
    return True


def main():
    fn = sys.argv[1]
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9
    S = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    rng = random.Random(20261127)
    tot = pm = hyp_ok = cyc_ok = 0
    bad = []
    for ln, line in enumerate(open(fn)):
        if ln >= lim:
            break
        rec = json.loads(line)
        fam = Fam(rec["family"], rec.get("name", str(ln)))
        tot += 1
        st = pm_structure(fam)
        if st is None:
            continue
        assert valid(fam), fam.name
        pm += 1
        pairs, part = st
        lab = arcs(fam)
        X = fam.X
        hy = 0
        for t in range(S):
            h = h_hyper(X, pairs, part, rng)
            if t == 0:
                assert check_cycle(X, h)
            if detH(fam, lab, h):
                hy = t + 1
                break
        cy = 0
        for t in range(S):
            if detH(fam, lab, h_cycle(X, rng)):
                cy = t + 1
                break
        hyp_ok += hy > 0
        cyc_ok += cy > 0
        if not hy:
            bad.append((fam.name, fam.a, fam.b, fam.m, cy > 0))
        print(f"{fam.name} ({fam.a},{fam.b}) m={fam.m} f={fam_f(fam)} hyper={'OK@%d' % hy if hy else 'ZERO'} "
              f"cycle={'OK@%d' % cy if cy else 'ZERO'}", flush=True)
    print(f"SUMMARY {os.path.basename(fn)}: families {tot}, perfect-matching n+1 {pm}, "
          f"hyperplane nonzero {hyp_ok}, full cycle-space nonzero {cyc_ok}, hyperplane-zero {len(bad)}")
    for b in bad[:50]:
        print("  HYPER-ZERO", b)


def fam_f(fam):
    from r4lib import f_ab
    return f_ab(fam.a, fam.b)


if __name__ == "__main__":
    main()
