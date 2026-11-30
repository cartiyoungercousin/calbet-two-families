"""Run a solver over family sets in parallel.  Usage: py run_e.py SOLVER out.jsonl budget SET [SET..] [--limit L]
SOLVER: tri_e (side choice) | tri_d (agent D's tri.solve)"""
import sys, json, random
from multiprocessing import Pool
from ecommon import *


def job(arg):
    solver, name, a, b, items, budget = arg
    rng = random.Random(hash(name) & 0xffffffff)
    if solver == "tri_e":
        import tri_e; res = tri_e.solve(items, a, b, rng, budget_s=budget)
    elif solver == "propE":
        import propE; res = propE.solve(items, a, b, rng, budget_s=budget)
    elif solver == "tri_d":
        import tri; res = tri.solve(items, a, b, rng, budget_s=budget)
    F, X, U, Ts = info(items)
    res.update(name=name, a=a, b=b, m=len(items), X=pc(X), U=pc(U))
    return res


if __name__ == "__main__":
    args = sys.argv[1:]; limit = None
    if "--limit" in args:
        k = args.index("--limit"); limit = int(args[k + 1]); del args[k:k + 2]
    solver, out, budget = args[0], args[1], float(args[2])
    fams = []
    for s in args[3:]:
        fams += load(s, limit)
    with Pool(11) as P, open(out, "w") as fo:
        for r in P.imap_unordered(job, [(solver,) + tuple(f) + (budget,) for f in fams]):
            fo.write(json.dumps(r) + "\n"); fo.flush()
    R = [json.loads(l) for l in open(out)]
    print(json.dumps(dict(solver=solver, families=len(R), certified=sum(r["ok"] for r in R),
                          e2e_fail=sum(1 for r in R if "end_to_end_tri" in r and not r["ok"]))))
    for r in R:
        if not r["ok"]:
            print("FAIL", {k: r[k] for k in r if k not in ("order", "ghosts")})
