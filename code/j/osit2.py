"""J: two-sided support certificate for regime-alpha e = 2 blocks (Theorem J4'):
choose supports S_x, S_y subset K for p_x, p_y (generic values on the support), g generic on T_C.
Diagonal i alive iff R_i = {r, s} has (r in S_x, s in S_y) or (s in S_x, r in S_y).
An x-arc is alive iff some monomial of it has all its p-points in S_x (same for y).
Certificate: all diagonals alive and the alive arcs acyclic.  CP-SAT search; every solution is
re-checked numerically: literal meet matrix of the block at the special point, triangular in the
returned order with nonzero diagonal.
Usage: py osit2.py OUT.jsonl   (re-runs the blocks that failed OSIT / OSIT-tri in logs/osit.jsonl)"""
import sys, json, random, glob
import numpy as np
from ortools.sat.python import cp_model
from jlib import *
from osit import block_entries


def solve2(I, K, C, tl=10.0):
    TC = sorted(set(I.T[l] for l in C))
    typ, ent = block_entries(I, K, C, TC)
    O = el(I.X & ~K); Kl = el(K)
    md = cp_model.CpModel()
    s = {(z, u): md.NewBoolVar("s%d_%d" % (z, u)) for z in O for u in Kl}
    for i in C:
        r, t = el(I.Rm[i]); x, y = O
        a = md.NewBoolVar(""); b = md.NewBoolVar("")
        md.AddBoolAnd([s[(x, r)], s[(y, t)]]).OnlyEnforceIf(a)
        md.AddBoolAnd([s[(x, t)], s[(y, r)]]).OnlyEnforceIf(b)
        md.AddBoolOr([a, b])
    k = len(C); pos = {i: md.NewIntVar(0, k - 1, "p%d" % i) for i in C}
    md.AddAllDifferent(list(pos.values()))
    for (i, j), (z, mons) in ent.items():
        if not mons: continue
        alive = md.NewBoolVar("")
        for P, pts in mons:
            lits = [s[(z, u)] for u in pts]
            # all pts in S_z  => alive
            md.AddBoolOr([l.Not() for l in lits] + [alive])
        md.Add(pos[i] < pos[j]).OnlyEnforceIf(alive)
    # prefer small supports
    md.Minimize(sum(s.values()))
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = tl; sv.parameters.num_workers = 1
    st = sv.Solve(md)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None if st == cp_model.INFEASIBLE else "timeout"
    Sx = {z: [u for u in Kl if sv.Value(s[(z, u)])] for z in O}
    order = sorted(C, key=lambda i: sv.Value(pos[i]))
    return dict(S={str(z): v for z, v in Sx.items()}, order=order)


def numcheck(I, K, C, sol, rng):
    O = el(I.X & ~K); n = I.n; Kl = el(K); posK = {u: t for t, u in enumerate(Kl)}
    Pspec = {}
    for z in O:
        v = np.zeros(n, dtype=np.int64)
        for u in sol["S"][str(z)]: v[posK[u]] = rnd(rng)
        Pspec[z] = v
    phi, pos = phiK(I, K, rng, Pspec=Pspec)
    TC = sorted(set(I.T[l] for l in C))
    F = F_on(I, K, pos, rng, support=TC)
    M = meet_literal(R.Fam(I.items), phi, F)
    od = sol["order"]; rk = {i: t for t, i in enumerate(od)}
    for i in C:
        if M[i, i] == 0: return False
        for j in C:
            if i != j and M[i, j] and rk[i] > rk[j]: return False
    return det(M[np.ix_(od, od)]) != 0


if __name__ == "__main__":
    rng = random.Random(8); out = open(sys.argv[1], "w")
    fams = {}
    for f in sorted(glob.glob(os.path.join(HERE, "logs", "ga_*_2_*.jsonl"))):
        for t, l in enumerate(open(f)):
            r = json.loads(l)
            if "items" in r:
                fams[os.path.basename(f) + "#%d" % t] = R.norm([(bm(A), bm(B)) for A, B in r["items"]])
    from collections import Counter
    agg = Counter()
    for l in open(os.path.join(HERE, "logs", "osit.jsonl")):
        r = json.loads(l)
        if r["tri"] is not None or r["name"] not in fams: continue
        I = Info(fams[r["name"]]); K = bm(r["K"]); C = r["C"]
        sol = solve2(I, K, C)
        if isinstance(sol, dict):
            ok = numcheck(I, K, C, sol, rng) or numcheck(I, K, C, sol, rng)
            assert ok, (r["name"], sol)
            agg["two-sided ok"] += 1
        else:
            agg[str(sol)] += 1
        out.write(json.dumps(dict(name=r["name"], K=r["K"], C=C, sol=sol)) + "\n"); out.flush()
    print(dict(agg))
