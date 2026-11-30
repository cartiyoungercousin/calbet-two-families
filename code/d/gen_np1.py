"""Families on |X| = n+1 points with U = X (every point a T-point): the case left open by Cor. O1.
For each x in X with K = X - x: O' condition (a), cyclic block I_x = {i : x in T_i} size, and
det N_K != 0 (GF(2^16), 3 draws).  Usage: py gen_np1.py a b seed seconds out.jsonl"""
import sys, json, random, time
from common import *
from exchange import cond_a


def main():
    a, b, seed, secs = map(int, sys.argv[1:5]); out = sys.argv[5]
    n = a + b - 2; N = n + 1; rng = random.Random(seed); t0 = time.time(); kept = 0
    with open(out, "a") as fo:
        while time.time() - t0 < secs:
            F = rfam.greedy(rng, a, b, N, tries=rng.choice([200, 600, 2000, 6000]))
            items = F.items
            if pc(F.X()) != N or pc(F.U()) != N: continue
            assert rfam.valid(F)
            recs = []
            for x in range(N):
                K = F.X() & ~(1 << x)
                Ix = [i for i, (A, B) in enumerate(items) if (A & B) >> x & 1]
                ca = cond_a(items, K)
                ok = detNK(items, K, rng.randrange(1 << 30)) if ca else None
                recs.append(dict(x=x, Ix=len(Ix), cond_a=ca, ok=ok))
            kept += 1
            fo.write(json.dumps(dict(a=a, b=b, m=len(items), Ks=recs,
                                     family=[[elems(A), elems(B)] for A, B in items])) + "\n"); fo.flush()
    print("kept", kept)

main()
