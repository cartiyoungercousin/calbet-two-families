"""Generate random valid families (referee greedy, biased to small U) and keep the 'hard' ones:
non-restricted, |U| <= n, and every K containing U has a cyclic K-digraph (Theorem O fails).
For each kept family test det N_K != 0 for EVERY K containing U (GF(2^16), 3 draws).
Usage: py gen_hard.py a b N seed count out.jsonl"""
import sys, json, random, time
from itertools import combinations
from common import *
from exchange import arc
from supU_survey import comps


def greedy_smallU(rng, a, b, N, Upool, tries):
    """greedy with T-pairs drawn inside Upool (forces |U| <= |Upool|)."""
    items = []; Ts = set(); U = 0; seen = set()
    for _ in range(tries):
        T = rng.sample(Upool, 2)
        rest = rng.sample([x for x in range(N) if x not in T], a + b - 4)
        A = bits(T + rest[:a - 2]); B = bits(T + rest[a - 2:])
        it = (A, B)
        if it in seen: continue
        if rfam.can_add(items, Ts, U, it):
            items.append(it); seen.add(it); Ts.add(A & B); U |= A & B
    return items


def main():
    a, b, N, seed, count = map(int, sys.argv[1:6]); out = sys.argv[6]
    n = a + b - 2; rng = random.Random(seed); kept = 0; tried = 0
    t0 = time.time()
    with open(out, "a") as fo:
        while kept < count and time.time() - t0 < 160:
            tried += 1
            usz = rng.choice(list(range(max(4, n - 2), n + 1)))
            Upool = rng.sample(range(N), usz)
            items = greedy_smallU(rng, a, b, N, Upool, rng.choice([300, 1000, 3000]))
            if len(items) < 3: continue
            # optionally drop random items to vary density
            fam = Fam(items); X = fam.X(); U = fam.U()
            if pc(X) == n or pc(U) > n: continue
            assert rfam.valid(fam)
            hard = True; Ks = []
            for add in combinations(elems(X & ~U), n - pc(U)):
                K = U | bits(add); Ks.append(K)
                arcs = [(i, j) for i in range(len(items)) for j in range(len(items)) if i != j and arc(items[i][0], items[j][1], K)]
                if not comps(len(items), arcs): hard = False; break
            if not hard: continue
            res = [detNK(items, K, rng.randrange(1 << 30)) for K in Ks]
            kept += 1
            fo.write(json.dumps(dict(a=a, b=b, N=N, m=len(items), X=pc(X), U=pc(U), nK=len(Ks), okK=sum(res),
                                     family=[[elems(A), elems(B)] for A, B in items])) + "\n"); fo.flush()
    print("tried", tried, "kept", kept)

main()
