"""J: control for Conjecture alpha.  Same generator as genalpha, but the validity test is replaced by
the weak test (only k in {i, j}: A_i & B_j not inside T_i or T_j), so the families are typically
INVALID.  Counts how often det N_K = 0 for some / every K containing U.
Usage: py control.py a b e u SECONDS SEED"""
import sys, random, time
from itertools import combinations
from jlib import *
import genalpha


def weak_valid(items):
    for i, (Ai, Bi) in enumerate(items):
        for j, (Aj, Bj) in enumerate(items):
            if i != j:
                W = Ai & Bj
                if W & ~(Ai & Bi) == 0 or W & ~(Aj & Bj) == 0: return False
    return True


if __name__ == "__main__":
    a, b, e, u = map(int, sys.argv[1:5]); secs = float(sys.argv[5]); rng = random.Random(int(sys.argv[6]))
    n = a + b - 2; t0 = time.time(); tot = inval = somefail = 0
    orig = genalpha.grow
    while time.time() - t0 < secs:
        pts = list(range(u)); rng.shuffle(pts)
        pool = [bm(pts[2 * t:2 * t + 2]) for t in range(u // 2)]
        # grow with the weak condition: monkeypatch by growing valid then adding weak-valid items
        it = orig(rng, a, b, e, u, pool, tries=1500, bias=0.6)
        # add up to 6 items that are weak-valid but not valid
        for _ in range(400):
            T = rng.choice(pool); rest = [p for p in range(n + e) if not (T >> p) & 1]; rng.shuffle(rest)
            A = T | bm(rest[:a - 2]); B = T | bm(rest[a - 2:a - 2 + b - 2])
            it2 = it + [(A, B)]
            if weak_valid(it2) and not valid_literal(it2):
                it = it2
            if len(it) > 0 and sum(1 for _ in [0]) and len(it) - 0 > 0 and not valid_literal(it) and rng.random() < 0.02:
                break
        if valid_literal(it) or len(it) < 4: continue
        I = Info(it)
        if I.e < 2 or pc(I.U) > n: continue
        tot += 1; anyf = False
        for ex in combinations(el(I.X & ~I.U), n - pc(I.U)):
            K = I.U | bm(ex)
            d, _ = N1det(I, K, rng, tries=3)
            if not d: anyf = True
        somefail += anyf
    print("invalid families", tot, "with some K>=U giving det N_K = 0:", somefail, flush=True)
