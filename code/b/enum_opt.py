"""Enumerate optimal families (m = f) on [N] up to isomorphism (SAT + blocking clauses +
canonical form under S_N by brute force).  Usage: enum_opt.py a b N [maxsol] [--norestrict]"""
import sys, json, itertools, threading
from pysat.solvers import Solver
from gsat import build, decode
sys.path.insert(0, '..')
from check import check, f
a, b, N = map(int, sys.argv[1:4]); maxsol = int(sys.argv[4]) if len(sys.argv) > 4 else 10**6
m = f(a, b); P, cl, L = build(a, b, N, m, '--norestrict' in sys.argv)
def canon(fam):
    tr = [(frozenset(A) - frozenset(B), frozenset(A) & frozenset(B), frozenset(B) - frozenset(A)) for A, B in fam]
    col = {x: 0 for x in range(N)}
    for _ in range(4):  # colour refinement on the labelled incidence structure
        icol = [tuple(sorted((l, col[x]) for l, s in enumerate(t) for x in s)) for t in tr]
        new = {x: (col[x], tuple(sorted((l, icol[i]) for i, t in enumerate(tr) for l, s in enumerate(t) if x in s))) for x in range(N)}
        keys = sorted(set(new.values())); col = {x: keys.index(new[x]) for x in range(N)}
    classes_ = {}
    for x in range(N): classes_.setdefault(col[x], []).append(x)
    groups = [classes_[k] for k in sorted(classes_)]
    best = None; pos0 = 0; starts = []
    for g in groups: starts.append(pos0); pos0 += len(g)
    for perms in itertools.product(*[itertools.permutations(g) for g in groups]):
        p = {}
        for st, pg in zip(starts, perms):
            for r, x in enumerate(pg): p[x] = st + r
        key = tuple(sorted(tuple(tuple(sorted(p[x] for x in s)) for s in t) for t in tr))
        if best is None or key < best: best = key
    return best
classes = {}; nsol = 0
with Solver(name='cadical195', bootstrap_with=cl) as S:
    while nsol < maxsol and S.solve():
        mod = S.get_model(); fam = decode(mod, a, b, N, m, L); nsol += 1
        assert check(fam, a, b)[0]
        c = canon(fam)
        if c not in classes:
            classes[c] = fam
            Tdeg = sorted(sum(1 for A, B in fam if x in set(A) & set(B)) for x in range(N))
            Tset = len(set(frozenset(set(A) & set(B)) for A, B in fam))
            print(json.dumps(dict(cls=len(classes), sol=nsol, Tdeg=Tdeg, distinctT=Tset)), flush=True)
        S.add_clause([-L[k, i, x] for i in range(m) for x in range(N) for k in 'SCT' if L[k, i, x] in set(l for l in mod if l > 0)])
print(json.dumps(dict(a=a, b=b, N=N, m=m, solutions=nsol, classes=len(classes))), flush=True)
json.dump(dict(a=a, b=b, N=N, classes=[c for c in classes.values()]), open(f"data/optclasses_a{a}_b{b}_N{N}.json", "w"))
