"""CP-SAT feasibility with certificate-resistance constraints (agent K).

A strong-valid PM family F with m >= f+1 violates every proved Lemma-N certificate, so:
 (D)  for every ordered (x, w0), w0 not in {x,x'}, the digraph D_0(x,w0) restricted to F has a
      directed cycle (CALBET_I Theorem D, refereed in REFEREE4 2.3);
 (E)  [option Ecert] for every perfect matching E of X disjoint from PM, the E-labelled arcs of F
      contain a directed cycle (2-factor certificate, see CALBET_K.md).
'Contains a cycle'  <=>  some nonempty Y within F in which every vertex has an out-neighbour in Y.
D_0(x,w0): b-arcs Pi->al, be->Pi (|A_i & B_j| = 2, label contains x');
           a-arcs al->be, al->Pi, Pi->be labelled exactly {x,w0}.
Redundant proved cuts: Theorem R per r-class, m - t_P <= f (apex triangles), Bollobas per T.
usage: feasD0.py a b time workers [allT] [Ecert] [Elim=k] [ge=K] [fix=file.json] [tag=..]"""
import sys, json, time
from math import comb
from ortools.sat.python import cp_model
from pmlib import items, conflicts, f_ab, valid_literal
from d0cuts import hard_class

a, b, tl, W = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
extra = sys.argv[5:]
opt = dict(e.split('=') for e in extra if '=' in e)
it = items(a, b); E = conflicts(a, b, it); Es = set(E); m = len(it); N = a + b - 1; F = f_ab(a, b)
md = cp_model.CpModel()
x = [md.NewBoolVar(f"x{i}") for i in range(m)]
for i, j in E:
    md.AddBoolOr([x[i].Not(), x[j].Not()])
tot = sum(x)
md.Add(tot >= int(opt.get('ge', F + 1)))
if 'max' in extra:
    md.Maximize(tot)
rc = [sum(x[i] for i in range(m) if it[i][3] == z) for z in range(N)]
for z in range(N):
    md.Add(rc[z] <= F)
for t in range(N // 2):
    tc = sum(x[i] for i in range(m) if it[i][2] == t)
    md.Add(tc <= comb(a + b - 4, a - 2))
    md.Add(tot - tc <= F)
    if 'allT' in extra:
        md.Add(tc >= 1)
if 'fix' in opt:
    fam = {(frozenset(A), frozenset(B)) for A, B in json.load(open(opt['fix']))}
    for i in range(m):
        md.Add(x[i] == int((it[i][0], it[i][1]) in fam))
else:
    for z in range(1, N):
        md.Add(rc[0] >= rc[z])     # symmetry: point 0 is a most popular r (Aut(PM) is point-transitive)


def compat(i, j):
    return (min(i, j), max(i, j)) not in Es


nY = 0; nA = 0
for xx in range(N):
    xp = xx ^ 1
    cl = hard_class(it, xx)
    hard = [i for i in range(m) if cl[i] != "o"]
    barc = {i: [] for i in hard}
    for i in hard:
        for j in hard:
            if i == j or not compat(i, j):
                continue
            Wd = it[i][0] & it[j][1]
            if len(Wd) == 2 and xp in Wd and (cl[i], cl[j]) in (("Pi", "al"), ("be", "Pi")):
                barc[i].append(j)
    for w0 in range(N):
        if w0 in (xx, xp):
            continue
        Wl = frozenset((xx, w0))
        out = {i: list(barc[i]) for i in hard}
        for i in hard:
            if not Wl <= it[i][0] or cl[i] == "be":
                continue
            for j in hard:
                if i == j or cl[j] == "al" or (cl[i], cl[j]) == ("Pi", "Pi"):
                    continue
                if it[i][0] & it[j][1] == Wl and compat(i, j):
                    out[i].append(j); nA += 1
        y = {i: md.NewBoolVar("") for i in hard}
        nY += len(y)
        md.AddBoolOr(list(y.values()))
        for i in hard:
            md.AddImplication(y[i], x[i])
            md.AddBoolOr([y[i].Not()] + [y[j] for j in out[i]])

if 'Ecert' in extra:
    def pms(pts):
        if not pts:
            yield []
            return
        u = pts[0]
        for k in range(1, len(pts)):
            w = pts[k]
            if w == u ^ 1:
                continue
            for rest in pms(pts[1:k] + pts[k + 1:]):
                yield [frozenset((u, w))] + rest
    Elist = list(pms(list(range(N))))
    import random as _r
    _r.Random(0).shuffle(Elist)
    lim = int(opt.get('Elim', len(Elist)))
    nE = 0
    byl = {}
    for i in range(m):
        Ai = it[i][0]
        for j in range(m):
            if i != j:
                Wd = Ai & it[j][1]
                if len(Wd) == 2 and compat(i, j):
                    byl.setdefault(Wd, []).append((i, j))
    for Em in Elist[:lim]:
        out = {i: [] for i in range(m)}
        for e in Em:
            for i, j in byl.get(e, ()):
                out[i].append(j)
        nodes = [i for i in range(m) if out[i]]
        if not nodes:
            md.Add(tot <= -1)
            continue
        y = {i: md.NewBoolVar("") for i in nodes}
        md.AddBoolOr(list(y.values()))
        for i in nodes:
            md.AddImplication(y[i], x[i])
            md.AddBoolOr([y[i].Not()] + [y[j] for j in out[i] if j in y])
        nE += 1
    print("E-certificates", nE, "of", len(Elist), flush=True)

print("model: y vars", nY, "a-arcs", nA, flush=True)
s = cp_model.CpSolver()
s.parameters.max_time_in_seconds = tl
s.parameters.num_workers = W
s.parameters.log_search_progress = True
s.parameters.log_to_stdout = True
t0 = time.time()
st = s.Solve(md)
ok = st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
fam = [(it[i][0], it[i][1]) for i in range(m) if s.Value(x[i])] if ok else []
print("RESULT", json.dumps(dict(a=a, b=b, extra=extra, status=s.StatusName(st), m=len(fam),
                                valid=valid_literal(fam) if fam else None, time=round(time.time() - t0, 1))))
if fam:
    json.dump([[sorted(A), sorted(B)] for A, B in fam], open(f"logs/feasD0_{a}_{b}_{opt.get('tag', 'x')}_FOUND.json", "w"))
