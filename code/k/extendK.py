"""Extend a Conjecture-K counterexample configuration C (P = {0,1}) by o_P items only (they never enter
M_0 for P), to a strong-valid family with every PM edge as a T, maximising size (CP-SAT, random weights).
Then test D' for every orientation and generic Lemma N.  usage: extendK.py a b conjK.json idx time seeds"""
import sys, os, json, random
from ortools.sat.python import cp_model
from pmlib import items, bad, pm, valid_literal
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd, f_ab
import itools
itools.partner = lambda fam, u: u ^ 1
from itools import M0, pair, H_matrix, random_cycle_space

a, b, fn, idx, tl, seeds = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
N = a + b - 1; PMs = set(pm(N))
rec = json.load(open(fn))[idx]
C = [(frozenset(A), frozenset(B)) for A, B in [rec["p"]] + rec["sol"]]
def okp(A1, B1, A2, B2): return not bad(A1, B2, PMs) and not bad(A2, B1, PMs)
def is_o(A, B):
    T = A & B
    if T == frozenset((0, 1)): return False
    if 0 in A and 0 not in B and 1 in B and 1 not in A: return False
    if 0 in B and 0 not in A and 1 in A and 1 not in B: return False
    return True
cand = [(A, B, t, r) for A, B, t, r in items(a, b) if is_o(A, B) and all(okp(A, B, A2, B2) for A2, B2 in C)]
n = len(cand); rng = random.Random(1)
print("o-candidates", n, flush=True)
out = []
for sd in range(seeds):
    md = cp_model.CpModel(); v = [md.NewBoolVar("") for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if not okp(cand[i][0], cand[i][1], cand[j][0], cand[j][1]): md.AddBoolOr([v[i].Not(), v[j].Not()])
    Tin = {A & B for A, B in C}
    for t in range(N // 2):
        if frozenset((2 * t, 2 * t + 1)) not in Tin:
            md.Add(sum(v[i] for i in range(n) if cand[i][2] == t) >= 1)
    md.Maximize(sum(rng.randint(90, 110) * v[i] for i in range(n)))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = 2; s.parameters.random_seed = sd
    st = s.Solve(md)
    F = C + [(cand[i][0], cand[i][1]) for i in range(n) if s.Value(v[i])]
    assert valid_literal(F)
    fam = Fam([[sorted(A), sorted(B)] for A, B in F])
    good = []
    for x in fam.X:
        K = [w for w in fam.X if w not in (x, x ^ 1)]
        g = any(det(M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, w ^ 1): rnd(rng) for w in K})[0]) for _ in range(4))
        good.append(g)
    ln = any(det(H_matrix(fam, random_cycle_space(fam.X, rng))) for _ in range(2))
    r = dict(a=a, b=b, m=fam.m, f=f_ab(a, b), allT=len(fam.Tset) == N // 2, Dp_ok=[x for x, g in zip(fam.X, good) if g], lemmaN=ln,
             family=[[sorted(A), sorted(B)] for A, B in F])
    print(json.dumps({k: v_ for k, v_ in r.items() if k != "family"}), flush=True)
    out.append(r)
json.dump(out, open(f"logs/extendK_{a}_{b}_{idx}.json", "w"))
