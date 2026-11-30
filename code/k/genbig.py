"""Generate large valid Hole-1 PM families with CP-SAT (random weights, allT), for stress-testing D'.
usage: genbig.py a b count time_each workers seed out.jsonl"""
import sys, json, random
from ortools.sat.python import cp_model
from pmlib import items, conflicts, valid_literal

a, b, cnt, tl, W, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
it = items(a, b); E = conflicts(a, b, it); m = len(it); N = a + b - 1
rng = random.Random(seed)
with open(out, "a") as fh:
    for c in range(cnt):
        md = cp_model.CpModel()
        x = [md.NewBoolVar(f"x{i}") for i in range(m)]
        for i, j in E:
            md.AddBoolOr([x[i].Not(), x[j].Not()])
        for t in range(N // 2):
            md.Add(sum(x[i] for i in range(m) if it[i][2] == t) >= 1)
        w = [rng.randint(90, 110) for _ in range(m)]
        md.Maximize(sum(w[i] * x[i] for i in range(m)))
        s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = W
        s.parameters.random_seed = rng.randint(0, 10**6)
        st = s.Solve(md)
        fam = [(it[i][0], it[i][1]) for i in range(m) if s.Value(x[i])]
        assert valid_literal(fam)
        fh.write(json.dumps({"name": f"k_{a}_{b}_s{seed}_{c}", "a": a, "b": b, "m": len(fam),
                             "family": [[sorted(A), sorted(B)] for A, B in fam]}) + "\n")
        fh.flush()
        print(c, len(fam), flush=True)
