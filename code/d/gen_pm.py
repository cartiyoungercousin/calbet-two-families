"""Search for counterexamples to Lemma N1 (K inside the ground set X): families on |X| = n+1 points
whose T-pairs form a perfect matching of X (n odd).  For K = X - x the partner of x is isolated in
T_K.  For each kept family: max rank of N_K over all x (K inside X), and over K = X - P + dummy
(P a T-pair).  Usage: py gen_pm.py a b seed seconds out.jsonl"""
import sys, json, random, time
from common import *


def main():
    a, b, seed, secs = map(int, sys.argv[1:5]); out = sys.argv[5]
    n = a + b - 2; N = n + 1; assert N % 2 == 0
    rng = random.Random(seed); t0 = time.time(); kept = 0; cex = 0
    with open(out, "a") as fo:
        while time.time() - t0 < secs:
            perm = list(range(N)); rng.shuffle(perm)
            pairs = [(perm[2 * t], perm[2 * t + 1]) for t in range(N // 2)]
            items = []; Ts = set(); U = 0; seen = set()
            for _ in range(rng.choice([500, 2000, 6000])):
                T = list(rng.choice(pairs))
                rest = rng.sample([x for x in range(N) if x not in T], a + b - 4)
                it = (bits(T + rest[:a - 2]), bits(T + rest[a - 2:]))
                if it in seen: continue
                if rfam.can_add(items, Ts, U, it):
                    items.append(it); seen.add(it); Ts.add(it[0] & it[1]); U |= it[0] & it[1]
            F = Fam(items)
            if pc(F.U()) != N or pc(F.X()) != N: continue
            assert rfam.valid(F)
            m = len(items); X = F.X()
            rin = max(max(rgf.rank(NK(items, X & ~(1 << x), random.Random(rng.random())).matrix()) for _ in range(2)) for x in range(N))
            rd = 0
            if rin < m:
                for P in Ts:
                    K = (X & ~P) | (1 << N)
                    rd = max(rd, max(rgf.rank(NK(items, K, random.Random(rng.random())).matrix()) for _ in range(2)))
                    if rd == m: break
                cex += 1
            kept += 1
            fo.write(json.dumps(dict(a=a, b=b, m=m, rank_inside=rin, rank_dummy=rd,
                                     family=[[elems(A), elems(B)] for A, B in items])) + "\n"); fo.flush()
    print("kept", kept, "N1-inside failures", cex)

main()
