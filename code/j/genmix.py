"""J (genmix, derived from genalpha): mixed outside sets.  Adversarial random families with |U| <= n and e = |X| - n >= 2 outside non-U points, biased
toward items whose outside points lie on both sides (these carry the D_K cycles).  For every family
and every n-set K containing U, test Lemma N1 (det N_K != 0 at a random GF(2^16) point, 3 tries).
Usage: py genmix.py OUT.jsonl a b e u SECONDS SEED  (u = size of the T-point pool; K: >=1 outside U-point and >=1 outside non-U point)"""
import sys, json, time, random
from itertools import combinations
from jlib import *
from n1beta import oprime_a
MIXONLY_ALLOW_ALPHA = False


def grow(rng, a, b, e, u, pool, tries=4000, bias=0.6):
    n = a + b - 2; N = n + e
    Upts = list(range(u)); Opts = list(range(u, N))  # non-U points: u..N-1 (K must contain U)
    items = []; Ts = set(); cross = []  # cross intersections
    def down_ok(W, Tset):
        if W == 0: return False
        if pc(W) == 1 and (W & ((1 << u) - 1)) and any(W & T for T in Tset): return False
        if W in Tset: return False
        return True
    for _ in range(tries):
        T = rng.choice(pool); rest = [p for p in range(N) if not (T >> p) & 1]
        rng.shuffle(rest)
        if rng.random() < bias:
            # put outside points on both sides
            o = [p for p in rest if p >= u]; k = [p for p in rest if p < u]
            rng.shuffle(o)
            ns = rng.randint(1, max(1, min(len(o) - 1, a - 2))); nc = rng.randint(1, max(1, min(len(o) - ns, b - 2)))
            S = o[:ns]; Cc = o[ns:ns + nc]
            k2 = k + o[ns + nc:]; rng.shuffle(k2)
            S += k2[:a - 2 - len(S)]; Cc += k2[a - 2 - ns:a - 2 - ns + b - 2 - nc]
        else:
            S = rest[:a - 2]; Cc = rest[a - 2:a - 2 + b - 2]
        if len(S) != a - 2 or len(Cc) != b - 2: continue
        A = T | bm(S); B = T | bm(Cc)
        if pc(A) != a or pc(B) != b or pc(A & B) != 2: continue
        newT = Ts | {T}
        # U-points: all of 0..u-1 counted as U only once covered; use literal down-set of current T's
        Uc = 0
        for t in newT: Uc |= t
        def bad(W):
            if W == 0: return True
            if pc(W) == 1 and (W & Uc): return True
            return W in newT
        ok = True
        for (Ai, Bi) in items:
            if bad(A & Bi) or bad(Ai & B): ok = False; break
        if ok and T not in Ts:
            for W in cross:
                if bad(W): ok = False; break
        if not ok: continue
        for (Ai, Bi) in items:
            cross.append(A & Bi); cross.append(Ai & B)
        items.append((A, B)); Ts = newT
    return items


if __name__ == "__main__":
    out, a, b, e, u, secs, seed = sys.argv[1], *map(int, sys.argv[2:6]), float(sys.argv[6]), int(sys.argv[7])
    rng = random.Random(seed); n = a + b - 2; t0 = time.time(); cnt = 0; fails = 0
    fo = open(out, "a")
    while time.time() - t0 < secs:
        # T pool: a perfect matching of U or a matching plus random extra edges
        pts = list(range(u)); rng.shuffle(pts)
        pool = [bm(pts[2 * t:2 * t + 2]) for t in range(u // 2)]
        for _ in range(rng.choice([0, 0, 1, 2, 4])):
            p, q = rng.sample(range(u), 2); pool.append(bm([p, q]))
        pool = list(set(pool))
        it = grow(rng, a, b, e, u, pool, tries=rng.choice([1500, 4000]), bias=rng.choice([0.3, 0.6, 0.9]))
        if len(it) < 3: continue
        I = Info(it)
        if not valid_literal(it) or I.e < 2: continue
        res = []
        for Kl in combinations(el(I.X), n):
            K = bm(Kl)
            if not (I.X & ~K & ~I.U): continue
            if pc(I.U & ~K) == 0 and not MIXONLY_ALLOW_ALPHA: continue
            if not oprime_a(I, K): continue
            comps = [c for c in sccs(I.m, I.DK(K)) if len(c) > 1]
            if not comps:
                res.append((el(K), 0, True)); continue
            d, _ = N1det(I, K, rng, tries=3)
            res.append((el(K), max(len(c) for c in comps), bool(d)))
        if not res: continue
        cnt += 1
        bad = [r for r in res if not r[2]]
        if bad: fails += 1
        rec = dict(a=a, b=b, e=I.e, U=pc(I.U), m=I.m, nK=len(res), cyc=sum(1 for r in res if r[1]),
                   maxscc=max(r[1] for r in res), failK=len(bad), allfail=len(bad) == len(res))
        if bad or rec["maxscc"] >= 4:
            rec["items"] = [[el(A), el(B)] for A, B in it]
        fo.write(json.dumps(rec) + "\n"); fo.flush()
    print("families", cnt, "with some failing K>=U", fails, flush=True)
