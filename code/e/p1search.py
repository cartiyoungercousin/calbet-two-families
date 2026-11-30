"""Are (P1) A-systems with every point a T-point and |ground| = dim+1 always c-independent?
Random greedy P1 systems; report c-rank deficiency.  Usage: py p1search.py a dim seconds seed"""
import sys, random, time, json
from itertools import combinations
from ecommon import *
import arec, crank


def main():
    a, dim, secs, seed = map(int, sys.argv[1:5]); rng = random.Random(seed)
    N = dim + 1; t0 = time.time(); worst = None; tested = 0
    while time.time() - t0 < secs:
        pairs = [bits(p) for p in combinations(range(N), 2)]
        k = rng.choice([2, 3, 4, N // 2])
        Tpool = rng.sample(pairs, k)
        sys_ = []; seen = set()
        for _ in range(3000):
            T = rng.choice(Tpool)
            S = rng.sample([x for x in range(N) if not (T >> x) & 1], a - 2)
            it = (T | bits(S), T)
            if it in seen: continue
            cand = sys_ + [it]
            if arec.P1(cand):
                sys_ = cand; seen.add(it)
        G = 0; U = 0
        for A, T in sys_: G |= A; U |= T
        if U != G or pc(G) != N: continue
        b = dim - a + 2
        r = crank.crank([(A, T) for A, T in sys_], a, b, rng)
        tested += 1
        defic = len(sys_) - r
        if worst is None or defic > worst[0] or (defic == worst[0] and len(sys_) > worst[1]):
            worst = (defic, len(sys_), r, g_alt(dim, a - 2), [[elems(A), elems(T)] for A, T in sys_])
    print(json.dumps(dict(a=a, dim=dim, tested=tested, worst_deficiency=worst[0], m=worst[1], rank=worst[2], g=worst[3])))
    if worst[0] > 0:
        json.dump(dict(a=a, dim=dim, system=worst[4]), open(f"data/p1_dependent_{a}_{dim}.json", "w"))

main()
