"""Merge compression at N = n+1: a family with exactly two groups (pairs missing point n, pairs
missing point y) merges n -> y into a family on [n] of the same size.  Test validity of the merge
on random greedy two-group families.  Usage: merge_test.py a b trials seed"""
import sys, random, json
sys.path.insert(0, '..')
from check import check
from randfam import greedy, to_sets, all_items
a, b, T, seed = map(int, sys.argv[1:5]); n = a + b - 2; N = n + 1; y = 0
rng = random.Random(seed)
pool = [it for it in all_items(a, b, N) if not ((it[0] | it[1] | it[2]) >> n & 1) or not ((it[0] | it[1] | it[2]) >> y & 1)]
ok = bad = 0; ex = None
for t in range(T):
    items = greedy(a, b, N, rng, tries=800, cands=pool)
    if all(not ((s | tt | c) >> n & 1) for s, tt, c in items): continue
    mv = lambda v: (v & ~(1 << n)) | (1 << y) if v >> n & 1 else v
    merged = [tuple(mv(v) for v in it) for it in items]
    fam2 = to_sets(merged, N)
    if len(set(merged)) == len(merged) and check(fam2, a, b)[0]: ok += 1
    else:
        bad += 1
        if ex is None or len(items) < len(ex): ex = items
print(json.dumps(dict(a=a, b=b, merge_valid=ok, merge_invalid=bad)))
if ex:
    sub = ex
    # shrink the example
    import itertools
    for r in range(2, len(ex) + 1):
        found = False
        for c in itertools.combinations(ex, r):
            c = list(c)
            if all(not ((s | tt | cc) >> n & 1) for s, tt, cc in c): continue
            merged = [tuple(((v & ~(1 << n)) | (1 << y)) if v >> n & 1 else v for v in it) for it in c]
            if not check(to_sets(merged, N), a, b)[0]: sub = c; found = True; break
        if found or r > 4: break
    for s, tt, c in sub: print('  S', [p for p in range(N) if s >> p & 1], 'T', [p for p in range(N) if tt >> p & 1], 'C', [p for p in range(N) if c >> p & 1])
    print('  after merge:', check(to_sets([tuple(((v & ~(1 << n)) | (1 << y)) if v >> n & 1 else v for v in it) for it in sub], N), a, b))
