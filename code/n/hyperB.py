"""Linear-pencil form of the global-hyperplane certificate with lambda == 1.

In char 2 with sum(l) = sigma, lambda == 1 gives h(u,w) = l_u + l_w + sigma [uw in T], so
    H(l)_ii = l(X - T_i),   H(l)_ij = l(A_i & B_j) if |A_i & B_j| = 2,  else 0,
with l(Z) = sum_{z in Z} l_z.  This is homogeneous linear in l (no constraint needed: scaling).
H(l) = sum_x l_x E_x.  Claim tested: det H(l) is not identically zero.

Modes:  B   l generic on all of X
        Bp  l generic on one point of each T-pair (the smaller label), 0 on the partner
        Bq  l generic on X minus one point
Usage: py -3.14 hyperB.py file.jsonl mode [limit] [S]
"""
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "referee4"))
from r4lib import Fam, det, rnd, valid
from hyperplane import pm_structure, arcs


def detHl(fam, lab, l):
    m = fam.m
    tot = 0
    for x in fam.X:
        tot ^= l[x]
    M = [[0] * m for _ in range(m)]
    for i in range(m):
        u, w = tuple(fam.T[i])
        M[i][i] = tot ^ l[u] ^ l[w]
    for i, j, (u, w) in lab:
        M[i][j] = l[u] ^ l[w]
    return det(M)


def main():
    fn, mode = sys.argv[1], sys.argv[2]
    lim = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
    S = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    rng = random.Random(5)
    pm = ok = 0
    zeros = []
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
        good = 0
        for t in range(S):
            if mode == "B":
                l = {x: rnd(rng) for x in fam.X}
            elif mode == "Bp":
                l = {x: (rnd(rng) if x == part[x][0] else 0) for x in fam.X}
            else:
                l = {x: (rnd(rng) if x != fam.X[-1] else 0) for x in fam.X}
            if detHl(fam, lab, l):
                good = t + 1
                break
        ok += good > 0
        if not good:
            zeros.append((fam.name, fam.a, fam.b, fam.m))
        print(f"{fam.name} ({fam.a},{fam.b}) m={fam.m} {mode}={'OK@%d' % good if good else 'ZERO'}", flush=True)
    print(f"SUMMARY {os.path.basename(fn)} mode {mode}: pm families {pm}, nonzero {ok}, zero {len(zeros)}")
    for z in zeros[:100]:
        print("  ZERO", z)


if __name__ == "__main__":
    main()
