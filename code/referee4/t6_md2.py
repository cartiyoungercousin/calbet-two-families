"""Item 3: MD_2 decompositions for the cores that O'/P6 leave (own CP-SAT model; every solution
re-checked literally part by part).  Usage: t6_md2.py tag [tag ...]"""
import sys, json, time
from itertools import combinations
from ortools.sat.python import cp_model
from r4lib import *

PARTS = ["00", "01", "10", "11"]


def md2(fam, tlimit=150):
    opts = []
    for i in range(fam.m):
        Si, Ci = sorted(fam.S[i]), sorted(fam.C[i])
        oi = []
        for rho in PARTS:
            p = rho.count("1")
            for D in combinations(Si, p):
                for E in combinations(Ci, 2 - p):
                    oi.append((rho, frozenset(D), frozenset(E)))
        opts.append(oi)
    mdl = cp_model.CpModel()
    x = [[mdl.NewBoolVar("x%d_%d" % (i, o)) for o in range(len(opts[i]))] for i in range(fam.m)]
    for i in range(fam.m):
        mdl.AddExactlyOne(x[i])
    inpart = {}
    for k in range(fam.m):
        for rho in PARTS:
            v = mdl.NewBoolVar("in%d_%s" % (k, rho))
            lits = [x[k][o] for o in range(len(opts[k])) if opts[k][o][0] == rho]
            mdl.AddMaxEquality(v, lits)
            inpart[(k, rho)] = v
    ncl = 0
    for i in range(fam.m):
        for j in range(fam.m):
            if i == j:
                continue
            for oi, (ri, Di, Ei) in enumerate(opts[i]):
                Ai = fam.items[i][0] - Di
                for oj, (rj, Dj, Ej) in enumerate(opts[j]):
                    if ri != rj:
                        continue
                    W = Ai & (fam.items[j][1] - Ej)
                    if len(W) >= 3:
                        continue
                    if not W:
                        mdl.AddBoolOr([x[i][oi].Not(), x[j][oj].Not()]); ncl += 1
                        continue
                    for k in range(fam.m):
                        if W <= fam.T[k]:
                            if k in (i, j):
                                mdl.AddBoolOr([x[i][oi].Not(), x[j][oj].Not()])
                            else:
                                mdl.AddBoolOr([x[i][oi].Not(), x[j][oj].Not(), inpart[(k, ri)].Not()])
                            ncl += 1
    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = tlimit
    sol.parameters.num_workers = 4
    st = sol.Solve(mdl)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return sol.StatusName(st), None
    choice = []
    for i in range(fam.m):
        for o in range(len(opts[i])):
            if sol.Value(x[i][o]):
                choice.append(opts[i][o])
    return "FEASIBLE", choice


def recheck(fam, choice):
    parts = {}
    for i, (rho, D, E) in enumerate(choice):
        assert D <= fam.S[i] and E <= fam.C[i] and len(D) == rho.count("1") and len(E) == 2 - len(D)
        parts.setdefault(rho, []).append((fam.items[i][0] - D, fam.items[i][1] - E))
    tot = 0
    desc = {}
    for rho, its in parts.items():
        sub = Fam(its)
        assert valid(sub), rho
        assert sub.a == fam.a - rho.count("1") and sub.b == fam.b - (2 - rho.count("1"))
        bnd = f_ab(sub.a, sub.b) if min(sub.a, sub.b) >= 2 else 0
        desc[rho] = (len(its), (sub.a, sub.b), bnd, min(sub.a, sub.b))
        tot += bnd
        assert len(its) <= bnd
    return desc


if __name__ == "__main__":
    cores = {tag: (nm, fam) for tag, nm, fam in load_cores()}
    for tag in sys.argv[1:]:
        nm, fam = cores[tag]
        t0 = time.time()
        st, ch = md2(fam)
        print(tag, "(%d,%d) m=%d e=%d |U|=%d" % (fam.a, fam.b, fam.m, fam.N - fam.n, len(fam.U)), st,
              "%.0fs" % (time.time() - t0), flush=True)
        if ch:
            d = recheck(fam, ch)
            print("   parts (size, type, bound, min(a,b)):", d,
                  "sum of bounds", sum(v[2] for v in d.values()), "f", f_ab(fam.a, fam.b))
