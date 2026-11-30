"""Stress families (agent E): item 0 has Y_0 & U = T_0 (every other T-pair avoids Y_0 except inside
T_0).  Random greedy growth + random-restart local search (remove one, re-grow), keeping validity and
the stress property.  Records families with m > C(n-2, a-2) (the d = 2 bound) if any.
Usage: py gen_stress.py a b N seed seconds out.jsonl"""
import sys, json, random, time
from math import comb
from ecommon import *
from rfam import can_add


def stress_ok(items):
    A0, B0 = items[0]; Y0 = A0 | B0; T0 = A0 & B0
    for A, B in items[1:]:
        if (A & B) & Y0 & ~T0:
            return False
    return True


def grow(rng, a, b, N, items, tries, pool_T):
    Ts = {A & B for A, B in items}; U = 0
    for t in Ts: U |= t
    seen = set(items)
    A0, B0 = items[0]; Y0 = A0 | B0; T0 = A0 & B0
    for _ in range(tries):
        T = rng.choice(pool_T)
        rest = rng.sample([x for x in range(N) if not (T >> x) & 1], a + b - 4)
        it = (T | bits(rest[:a - 2]), T | bits(rest[a - 2:]))
        if it in seen: continue
        if (T & Y0 & ~T0): continue
        if can_add(items, Ts, U, it):
            items.append(it); seen.add(it); Ts.add(T); U |= T
    return items


def main():
    a, b, N, seed, secs = map(int, sys.argv[1:6]); out = sys.argv[6]
    n = a + b - 2; rng = random.Random(seed); t0 = time.time()
    best = 0; d2 = comb(n - 2, a - 2)
    with open(out, "a") as fo:
        while time.time() - t0 < secs:
            pts = list(range(N)); rng.shuffle(pts)
            Y0 = pts[:n]; T0 = Y0[:2]
            item0 = (bits(T0 + Y0[2:a]), bits(T0 + Y0[a:]))
            outside = [x for x in range(N) if x not in Y0]
            # T-pool: T0, pairs inside (outside u T0) not meeting Y0 outside T0
            cand = outside + T0
            pool_T = [bits([x, y]) for i, x in enumerate(cand) for y in cand[i + 1:]]
            rng.shuffle(pool_T); pool_T = pool_T[:rng.choice([2, 3, 4, 6, len(pool_T)])]
            if bits(T0) not in pool_T: pool_T.append(bits(T0))
            items = grow(rng, a, b, N, [item0], 6000, pool_T)
            for _ in range(30):     # local search: drop k random non-0 items and regrow
                if len(items) < 3: break
                keep = [items[0]] + rng.sample(items[1:], max(1, len(items) - 1 - rng.choice([1, 2, 3])))
                new = grow(rng, a, b, N, keep, 3000, pool_T)
                if len(new) >= len(items): items = new
            assert rfam.valid(Fam(items)) and stress_ok(items)
            m = len(items)
            if m > best or m > d2:
                best = max(best, m)
                fo.write(json.dumps(dict(a=a, b=b, N=N, m=m, d2bound=d2, f=f_bound(a, b), X=pc(Fam(items).X()),
                                         U=pc(Fam(items).U()), family=[[elems(A), elems(B)] for A, B in items])) + "\n")
                fo.flush()
    print(json.dumps(dict(a=a, b=b, N=N, best=best, d2bound=d2, f=f_bound(a, b))))

main()
