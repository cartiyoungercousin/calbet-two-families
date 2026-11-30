"""Adversarial local search for D' failures at several T-pairs (heuristic).
Start: a family F in which D' fails at both orientations of P0 = {0,1} (extendK output).
Moves only add/remove items that are o for P0, so M_0 at P0 (hence its failure) never changes.
Objective: sum over the other orientations x of the generic nullity of M_0(x) (rank at a random
GF(2^16) point, 2 draws, max rank), plus a large bonus per orientation with full failure.
Constraint: strong validity, every PM edge a T.  Saturation is reported, not enforced.
usage: advD.py a b extendK.json idx iters seed"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, rank, rnd
import itools
itools.partner = lambda fam, u: u ^ 1
from itools import M0, pair
from pmlib import items, pm, bad
from itertools import combinations

a, b, fn, idx, iters, seed = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
ANY = len(sys.argv) > 7 and sys.argv[7] == 'any'   # also move hard items of P0, keeping D' failure at P0
N = a + b - 1; PMs = set(pm(N)); rng = random.Random(seed)
ok = lambda i, j: not bad(i[0], j[1], PMs) and not bad(j[0], i[1], PMs)
def is_o0(A, B):
    if A & B == frozenset((0, 1)): return False
    if 0 in A and 0 not in B and 1 in B and 1 not in A: return False
    if 0 in B and 0 not in A and 1 in A and 1 not in B: return False
    return True
F = [(frozenset(A), frozenset(B)) for A, B in json.load(open(fn))[idx]["family"]]
fixed = [] if ANY else [u for u in F if not is_o0(*u)]
pool = [(A, B) for A, B, t, r in items(a, b) if (ANY or is_o0(A, B)) and all(ok((A, B), c) for c in fixed)]
cur = list(F) if ANY else [u for u in F if is_o0(*u)]
from r4lib import det
def p0fails(Fl):
    fam = Fam([[sorted(A), sorted(B)] for A, B in Fl])
    for x in (0, 1):
        K = [w for w in range(N) if w not in (x, x ^ 1)]
        if any(det(M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, w ^ 1): rnd(rng) for w in K})[0]) for _ in range(2)): return False
    return True

def nullities(Fl):
    fam = Fam([[sorted(A), sorted(B)] for A, B in Fl]); out = {}
    for x in range(2, N):
        K = [w for w in range(N) if w not in (x, x ^ 1)]
        best = 0
        for _ in range(2):
            M, hard, cl = M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, w ^ 1): rnd(rng) for w in K})
            best = max(best, rank(M))
        out[x] = len(M) - best
    return out

def score(nl):
    return sum(nl.values()) + 100 * sum(1 for v in nl.values() if v > 0)

def allT(Fl):
    return len({A & B for A, B in Fl}) == N // 2

def saturated(Fl):
    labs = set()
    for A, B in Fl:
        for C, D in Fl:
            W = A & D
            if len(W) == 2: labs.add(W)
    return all(frozenset(p) in labs for p in combinations(range(N), 2) if p[0] // 2 != p[1] // 2)

nl = nullities(fixed + cur); sc = score(nl); best = (sc, nl, list(cur))
print("start m", len(fixed) + len(cur), "nullities", nl, flush=True)
for it_ in range(iters):
    new = list(cur)
    if rng.random() < 0.5 and new:
        new.pop(rng.randrange(len(new)))
    else:
        cand = [u for u in rng.sample(pool, min(200, len(pool))) if u not in new and all(ok(u, v) for v in new)]
        if not cand: continue
        new.append(rng.choice(cand))
    if not allT(fixed + new): continue
    if ANY and not p0fails(new): continue
    nl2 = nullities(fixed + new); sc2 = score(nl2)
    if sc2 >= sc or rng.random() < 0.02:
        cur, sc, nl = new, sc2, nl2
        if sc > best[0]:
            best = (sc, nl, list(cur)); print(it_, "m", len(fixed) + len(cur), "score", sc, {k: v for k, v in nl.items() if v}, flush=True)
Fb = fixed + best[2]
res = dict(a=a, b=b, m=len(Fb), nullities=best[1], saturated=saturated(Fb), family=[[sorted(A), sorted(B)] for A, B in Fb])
print("BEST", json.dumps({k: v for k, v in res.items() if k != "family"}))
json.dump(res, open(f"logs/advD_{a}_{b}_{idx}_s{seed}{'_any' if ANY else ''}.json", "w"))
