r"""Iterated local search for large valid families on [N] (lower bounds; non-restricted option).
Family = list of items (S,T,C bitmasks).  Kick: force in a random item c (an 'outside' item, i.e.
U_c != [n], with prob q), then repair by deleting items involved in violations (never c), then
greedily re-add pool items in random order.  Accept if size does not drop.  Tracks the best
non-restricted family (some U_i != the most common U).
Usage: ils.py a b N iters seed [q]"""
import sys, json, random, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from check import check, f, calbet_example
from randfam import Fam, all_items, to_sets

def pc(x): return bin(x).count('1')

def violations(items):
    """list of (i,j,k) violated, plus the forced-bad (i,j) with W empty or inside T_i/T_j (k=None)."""
    A = [s | t for s, t, c in items]; B = [c | t for s, t, c in items]; T = [t for s, t, c in items]
    Tset = {}
    for k, t in enumerate(T): Tset.setdefault(t, []).append(k)
    U = {}
    for k, t in enumerate(T):
        for x in range(t.bit_length()):
            if t >> x & 1: U.setdefault(1 << x, []).append(k)
    out = []
    for i in range(len(items)):
        for j in range(len(items)):
            if i == j: continue
            W = A[i] & B[j]
            if pc(W) > 2: continue
            if W == 0: out.append((i, j, None)); continue
            ks = U.get(W, []) if pc(W) == 1 else Tset.get(W, [])
            if ks: out.append((i, j, ks))
    return out

def repair(items, keep, rng):
    while True:
        v = violations(items)
        if not v: return items
        i, j, ks = rng.choice(v)
        cand = [x for x in ([i, j] + (ks or [])) if x != keep]
        r = rng.choice(cand); items = items[:r] + items[r + 1:]
        if keep is not None and r < keep: keep -= 1

def fill(items, pool, rng):
    F = Fam()
    for it in items: F.add(it)
    order = pool[:]; rng.shuffle(order)
    S = set(items)
    for it in order:
        if it not in S and F.can_add(it): F.add(it); S.add(it)
    return F.items

def nonres(items):
    us = [s | t | c for s, t, c in items]
    return len(set(us)) > 1

def run(a, b, N, iters, seed, q=0.7, log=None):
    rng = random.Random(seed); n = a + b - 2; pool = all_items(a, b, N)
    inside = [it for it in pool if (it[0] | it[1] | it[2]) == (1 << n) - 1]
    outside = [it for it in pool if (it[0] | it[1] | it[2]) != (1 << n) - 1]
    cur = fill([], inside, rng)  # a maximal restricted family
    best_nr = []
    for step in range(iters):
        c = rng.choice(outside if rng.random() < q else pool)
        if c in cur: continue
        new = cur + [c]; new = repair(new, len(new) - 1, rng); new = fill(new, pool, rng)
        if len(new) >= len(cur) - (1 if rng.random() < 0.05 else 0): cur = new
        if nonres(cur) and len(cur) > len(best_nr):
            best_nr = list(cur)
            if log: print(json.dumps(dict(step=step, best_nonres=len(best_nr))), file=log, flush=True)
    return best_nr

if __name__ == "__main__":
    a, b, N, iters, seed = map(int, sys.argv[1:6]); q = float(sys.argv[6]) if len(sys.argv) > 6 else 0.7
    best = run(a, b, N, iters, seed, q, log=sys.stdout)
    fam = to_sets(best, N); ok = check(fam, a, b)[0]
    json.dump(dict(a=a, b=b, family=fam), open(f"data/ils_a{a}_b{b}_N{N}_s{seed}.json", "w"))
    out = dict(a=a, b=b, N=N, seed=seed, best_nonres=len(best), check=ok, f=f(a, b),
               distinct_U=len(set(frozenset(A) | frozenset(B) for A, B in fam)))
    if ok and len(best) > f(a, b): out['COUNTEREXAMPLE'] = True
    print(json.dumps(out), flush=True)
