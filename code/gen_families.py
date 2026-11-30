"""Generate large valid GENERAL families: CP-SAT max on a random subset of items (forcing
some items outside any n-set), random weights for diversity. Output: data/fams_a{a}_b{b}_N{N}.json"""
import sys, random, json, time
from ortools.sat.python import cp_model
from model import items
from check import check, f

def solve_subset(its, a, b, N, rng, tl):
    m = len(its)
    Am = [sum(1 << x for x in A) for A, _, _ in its]; Bm = [sum(1 << x for x in B) for _, B, _ in its]; Tm = [sum(1 << x for x in T) for _, _, T in its]
    M = cp_model.CpModel(); x = [M.NewBoolVar("") for _ in range(m)]
    Ps = sorted(set(Tm)); e = {P: M.NewBoolVar("") for P in Ps}; c = {v: M.NewBoolVar("") for v in range(N)}
    for i in range(m): M.AddImplication(x[i], e[Tm[i]])
    for P in Ps:
        for v in range(N):
            if P >> v & 1: M.AddImplication(e[P], c[v])
    for i in range(m):
        for j in range(m):
            if i == j: continue
            w = Am[i] & Bm[j]
            if w.bit_count() >= 3: continue
            if w & ~Tm[i] == 0 or w & ~Tm[j] == 0:
                M.AddBoolOr([x[i].Not(), x[j].Not()])
            elif w.bit_count() == 1:
                M.AddBoolOr([x[i].Not(), x[j].Not(), c[w.bit_length() - 1].Not()])
            elif w in e:
                M.AddBoolOr([x[i].Not(), x[j].Not(), e[w].Not()])
    wts = [rng.randint(90, 110) for _ in range(m)]
    M.Maximize(sum(wi * xi for wi, xi in zip(wts, x)))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = 4
    st = s.Solve(M)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): return None
    return [(sorted(its[i][0]), sorted(its[i][1])) for i in range(m) if s.BooleanValue(x[i])]

if __name__ == "__main__":
    a, b, N, K, reps, tl = map(int, sys.argv[1:7])
    rng = random.Random(a * 1000 + b * 100 + N)
    allits = items(N, a, b); out = []
    fn = f"data/fams_a{a}_b{b}_N{N}.json"
    for r in range(reps):
        sub = rng.sample(allits, min(K, len(allits)))
        fam = solve_subset(sub, a, b, N, rng, tl)
        if fam is None: continue
        ok = check(fam, a, b)[0]
        used = len(set().union(*[set(A) | set(B) for A, B in fam]))
        out.append(dict(family=fam, valid=ok, m=len(fam), used=used))
        json.dump(dict(a=a, b=b, N=N, families=out), open(fn, "w"))
        print(json.dumps(dict(rep=r, m=len(fam), valid=ok, used=used, f=f(a, b))), flush=True)
