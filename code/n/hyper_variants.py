"""Specialisations of the global-hyperplane certificate (see hyperplane.py).

  A: lambda generic,  l generic             (D_F itself)
  B: lambda == 1,     l generic over GF(2^16)
  C: lambda generic,  l = indicator of an odd set S (l in GF(2)^X, sum = 1)
  D: lambda == 1,     l = indicator of an odd set S  -> H is a 0/1 matrix; det over GF(2).
     For D every odd S is tried (2^(N-1) sets), so "D fails" is exact.

In D, h(P) = 1 + |S & P| and h(u,w) = [u in S] + [w in S] for u, w in different pairs, i.e. the
edge set is the cut delta(S) between pairs plus the T-pairs not split by S.

Usage: py -3.14 hyper_variants.py file.jsonl [limit] [S]
"""
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "referee4"))
sys.path.insert(0, os.path.join(HERE, "..", "k"))
from r4lib import Fam, det, mul, rnd
from gf2m0 import det2
from hyperplane import pm_structure, arcs, detH


def h_of(X, pairs, part, lam, l):
    h = {}
    for ii, u in enumerate(X):
        for w in X[ii + 1:]:
            if part[u] == part[w]:
                h[(u, w)] = mul(lam[part[u]], 1 ^ l[u] ^ l[w])
            else:
                h[(u, w)] = mul(l[u], lam[part[w]]) ^ mul(l[w], lam[part[u]])
    return h


def gen_l(X, rng):
    l = {x: rng.randrange(65536) for x in X[:-1]}
    s = 0
    for x in X[:-1]:
        s ^= l[x]
    l[X[-1]] = 1 ^ s
    return l


def odd_sets(X):
    N = len(X)
    for mask in range(1 << N):
        if bin(mask).count("1") % 2 == 1:
            yield {X[k]: (mask >> k) & 1 for k in range(N)}


def variant_D(fam, lab, X, part):
    m = fam.m
    cnt = 0
    for l in odd_sets(X):
        rows = [0] * m
        for i in range(m):
            u, w = sorted(fam.T[i])
            if (1 ^ l[u] ^ l[w]) & 1:
                rows[i] |= 1 << i
        for i, j, W in lab:
            u, w = W
            if l[u] ^ l[w]:
                rows[i] |= 1 << j
        if det2(rows, m):
            cnt += 1
    return cnt


def main():
    fn = sys.argv[1]
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9
    S = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    rng = random.Random(11)
    agg = {"A": 0, "B": 0, "C": 0, "D": 0}
    pm = 0
    for ln, line in enumerate(open(fn)):
        if ln >= lim:
            break
        rec = json.loads(line)
        fam = Fam(rec["family"], rec.get("name", str(ln)))
        st = pm_structure(fam)
        if st is None:
            continue
        pm += 1
        pairs, part = st
        lab = arcs(fam)
        X = fam.X
        res = {}
        one = {p: 1 for p in pairs}
        for key in "ABC":
            ok = 0
            for t in range(S):
                lam = {p: rnd(rng) for p in pairs} if key in "AC" else one
                if key == "C":
                    l = {x: rng.randrange(2) for x in X[:-1]}
                    s = 0
                    for x in X[:-1]:
                        s ^= l[x]
                    l[X[-1]] = 1 ^ s
                else:
                    l = gen_l(X, rng)
                if detH(fam, lab, h_of(X, pairs, part, lam, l)):
                    ok = t + 1
                    break
            res[key] = ok
        nd = variant_D(fam, lab, X, part)
        res["D"] = nd
        for k in agg:
            agg[k] += res[k] > 0
        nodd = 1 << (len(X) - 1)
        print(f"{fam.name} ({fam.a},{fam.b}) m={fam.m}  A={'OK' if res['A'] else 'ZERO'} "
              f"B={'OK' if res['B'] else 'ZERO'} C={'OK' if res['C'] else 'ZERO(sampled)'} "
              f"D={nd}/{nodd} odd sets nonsingular", flush=True)
    print(f"SUMMARY {os.path.basename(fn)}: pm families {pm}; nonzero A {agg['A']}, B {agg['B']}, "
          f"C {agg['C']}, D {agg['D']}")


if __name__ == "__main__":
    main()
