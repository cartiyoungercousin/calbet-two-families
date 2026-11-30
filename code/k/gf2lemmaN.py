"""GF(2) Lemma N: for an even subgraph E of K_X (vertex degrees even), H(E) is the 0/1 matrix with
H_ii = [T_i in E], H_ij = [|A_i∩B_j| = 2 and A_i∩B_j in E].  det_GF(2) H(E) = 1  => (Lemma V over a
char-2 field containing GF(2)) det H != 0 => m <= f.  Sample random E; report success rate."""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam
from itertools import combinations
from gf2m0 import det2
fn, lim, S = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rng = random.Random(7)
res = []
for ln, line in enumerate(open(fn)):
    if ln >= lim: break
    fam = Fam(json.loads(line)["family"]); X = fam.X; m = fam.m
    lab = {}
    for i in range(m):
        for j in range(m):
            if i != j:
                W = fam.W(i, j)
                if len(W) == 2: lab[(i, j)] = W
    good = 0
    for _ in range(S):
        # random even subgraph: XOR of random triangles at X[0]
        E = set()
        u0 = X[0]
        for u, w in combinations(X[1:], 2):
            if rng.random() < 0.5:
                for e in (frozenset((u0, u)), frozenset((u, w)), frozenset((u0, w))):
                    E ^= {e}
        rows = [0] * m
        for i in range(m):
            if fam.T[i] in E: rows[i] |= 1 << i
        for (i, j), W in lab.items():
            if W in E: rows[i] |= 1 << j
        good += det2(rows, m)
    res.append(good / S)
print(fn, "families", len(res), "min rate", min(res), "mean", sum(res) / len(res), "zero-rate fams", sum(1 for r in res if r == 0))
