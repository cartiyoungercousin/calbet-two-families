"""For the restricted extremal family F (Calbet's example on [n]) and each item o using a point
outside [n] (on [n+1]), compute the minimum number of F-items to delete so that (F - R) + o is valid
(exact, CP-SAT on the violation hypergraph).  Usage: addout.py a b"""
import sys, json, itertools
from collections import Counter
from ortools.sat.python import cp_model
sys.path.insert(0, '..')
from check import calbet_example, check, f
from randfam import all_items, to_sets
def pc(x): return bin(x).count('1')
a, b = map(int, sys.argv[1:3]); n = a + b - 2; N = n + 1
F = []
for A, B in calbet_example(a, b):
    A = {x - 1 for x in A}; B = {x - 1 for x in B}; T = A & B; mk = lambda L: sum(1 << q for q in L)
    F.append((mk(A - T), mk(T), mk(B - T)))
def viol_sets(items, oi):
    """minimal bad index sets {i,j,k} (W_ij inside T_k) that involve the item oi."""
    A = [s | t for s, t, c in items]; B = [c | t for s, t, c in items]; T = [t for s, t, c in items]
    m = len(items); out = set()
    for i in range(m):
        for j in range(m):
            if i == j: continue
            W = A[i] & B[j]
            if pc(W) > 2: continue
            if oi in (i, j):
                for k in range(m):
                    if W & T[k] == W: out.add(frozenset((i, j, k)))
            elif W & T[oi] == W: out.add(frozenset((i, j, oi)))
    return out
outs = [it for it in all_items(a, b, N) if (it[0] | it[1] | it[2]) >> n & 1]
res = Counter(); best = None
for o in outs:
    items = F + [o]; oi = len(F)
    vs = viol_sets(items, oi)
    if any(v == frozenset([oi]) for v in vs): continue
    M = cp_model.CpModel(); keep = [M.NewBoolVar('k') for _ in F]
    for v in vs:
        M.AddBoolOr([keep[i].Not() for i in v if i != oi])
    M.Maximize(sum(keep)); s = cp_model.CpSolver(); s.parameters.num_workers = 1; s.Solve(M)
    kept = int(s.ObjectiveValue()); res[len(F) - kept] += 1
    if best is None or kept > best[0]:
        best = (kept, [F[i] for i in range(len(F)) if s.Value(keep[i])] + [o])
fam = to_sets(best[1], N)
print(json.dumps(dict(a=a, b=b, f=f(a, b), outside_items=len(outs), min_deletions_hist=dict(sorted(res.items())),
                      best_size=len(fam), check=check(fam, a, b)[0])))
json.dump(dict(a=a, b=b, family=fam), open(f"data/addout_a{a}_b{b}.json", "w"))
