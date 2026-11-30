r"""Compression experiments.  A family is restricted iff all U_i = A_i | B_i coincide.

(1) shift_test: classical simultaneous shift s_{y->x} applied pair-wise (relabel y as x in pair i
    whenever y in U_i, x not in U_i; skip if the image already exists).  Reports how often the
    shifted family stays valid.
(2) descend: single-pair moves toward a core X0 (X0 ranges over the U_i): replace pair i by ANY
    item i' with |U_i' - X0| < |U_i - X0| such that the family stays valid.  If a non-restricted
    family admits no such move for every core, single-pair compressions are insufficient.
Usage: compress.py fam.json [mode] [N]"""
import sys, json, random, os, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from check import check
from randfam import Fam, all_items

def to_items(fam):
    m = lambda L: sum(1 << q for q in L); out = []
    for A, B in fam:
        A, B = set(A), set(B); T = A & B; out.append((m(A - T), m(T), m(B - T)))
    return out

def U(it): return it[0] | it[1] | it[2]

def valid_items(items):
    F = Fam()
    for it in items:
        if not F.can_add(it): return False
        F.add(it)
    return True

def shift(items, x, y):
    out = []; seen = set(items)
    for it in items:
        if (U(it) >> y & 1) and not (U(it) >> x & 1):
            sw = tuple((v & ~(1 << y)) | (1 << x) if v >> y & 1 else v for v in it)
            if sw not in seen: out.append(sw); continue
        out.append(it)
    return out

def shift_test(items, N, rng, trials=200):
    ok = tot = 0
    for _ in range(trials):
        x, y = rng.sample(range(N), 2)
        sh = shift(items, x, y)
        if sh == items: continue
        tot += 1; ok += valid_items(sh)
    return ok, tot

def moves(items, X0, pool):
    """yield (i, new) valid single-pair moves strictly reducing |U_i - X0|."""
    for i, it in enumerate(items):
        d = bin(U(it) & ~X0).count('1')
        if d == 0: continue
        F = Fam()
        for j, jt in enumerate(items):
            if j != i: F.add(jt)
        for new in pool:
            if bin(U(new) & ~X0).count('1') < d and new not in F.items and F.can_add(new):
                yield i, new; break

def descend(items, N, pool, rng):
    sup = 0
    for it in items: sup |= U(it)
    pts = [p for p in range(N) if sup >> p & 1]; nn = bin(U(items[0])).count("1")
    cores = [sum(1 << p for p in c) for c in itertools.combinations(pts, nn)]
    res = {}
    for X0 in cores:
        cur = list(items); steps = 0
        while True:
            pot = sum(bin(U(it) & ~X0).count('1') for it in cur)
            if pot == 0: res[X0] = ('restricted', steps); break
            mv = next(moves(cur, X0, pool), None)
            if mv is None: res[X0] = ('stuck', pot); break
            cur[mv[0]] = mv[1]; steps += 1
        if res[X0][0] == 'restricted': break
    return res, cur

if __name__ == "__main__":
    d = json.load(open(sys.argv[1])); a, b = d['a'], d['b']; mode = sys.argv[2] if len(sys.argv) > 2 else 'both'
    fam = d['family']; N = int(sys.argv[3]) if len(sys.argv) > 3 else 1 + max(max(A + B) for A, B in fam)
    items = to_items(fam); rng = random.Random(0)
    assert valid_items(items) == check(fam, a, b)[0] == True
    if mode in ('shift', 'both'): print('shift valid/total', shift_test(items, N, rng))
    if mode in ('descend', 'both'):
        pool = all_items(a, b, N); rng.shuffle(pool)
        res, cur = descend(items, N, pool, rng)
        print('descend', {bin(k): v for k, v in res.items()})
