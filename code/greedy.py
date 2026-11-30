"""Randomised greedy maximal valid families on [N] (fast, bitmasks). Optional seed = restricted
extremal example on the first n elements with r random pairs deleted first (to get near-extremal
families that spill outside an n-set).  Output data/greedy_a{a}_b{b}_N{N}_s{seed}.json"""
import sys, random, json
from itertools import combinations
from check import check, calbet_example, f

def run(a, b, N, reps, seed, start_extremal=0):
    rng = random.Random(seed); out = []
    allT = list(combinations(range(N), 2))
    for r in range(reps):
        chosen = []  # (Am, Bm, Tm)
        small = []   # list of cross W masks with popcount <= 2 (incl 0), i != j
        Tset = set(); Uall = 0
        def compatible(Am, Bm, Tm):
            if any(w & ~Tm == 0 for w in small): return None  # new T would contain an old cross W
            newW = []
            for (A2, B2, T2) in chosen:
                for w in (Am & B2, A2 & Bm):
                    if w.bit_count() <= 2:
                        if w & ~Tm == 0: return None
                        if any(w & ~t == 0 for t in Tset): return None
                        newW.append(w)
            return newW
        def add(Am, Bm, Tm, newW):
            chosen.append((Am, Bm, Tm)); small.extend(newW); Tset.add(Tm)
        if start_extremal:
            ex = calbet_example(a, b); rng.shuffle(ex)
            ex = ex[start_extremal:]
            for A, B in ex:
                Am = sum(1 << (x - 1) for x in A); Bm = sum(1 << (x - 1) for x in B)
                nw = compatible(Am, Bm, Am & Bm); assert nw is not None
                add(Am, Bm, Am & Bm, nw)
        fails = 0
        while fails < 20000:
            X = list(range(N)); rng.shuffle(X)
            T = (1 << X[0]) | (1 << X[1]); S = sum(1 << x for x in X[2:a]); C = sum(1 << x for x in X[a:a + b - 2])
            Am, Bm = S | T, T | C
            nw = compatible(Am, Bm, T)
            if nw is None: fails += 1; continue
            add(Am, Bm, T, nw); fails = 0
        fam = [([x for x in range(N) if A >> x & 1], [x for x in range(N) if B >> x & 1]) for A, B, _ in chosen]
        ok = check(fam, a, b)[0]
        used = len(set().union(*[set(A) | set(B) for A, B in fam]))
        out.append(dict(family=fam, valid=ok, m=len(fam), used=used))
        print(json.dumps(dict(rep=r, m=len(fam), valid=ok, used=used, f=f(a, b))), flush=True)
    return out

if __name__ == "__main__":
    a, b, N, reps, seed, se = map(int, sys.argv[1:7])
    out = run(a, b, N, reps, seed, se)
    json.dump(dict(a=a, b=b, N=N, families=out), open(f"data/greedy_a{a}_b{b}_N{N}_s{seed}_e{se}.json", "w"))
