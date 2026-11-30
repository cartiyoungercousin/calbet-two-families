"""Search for a lambda-monomial of det M' with a UNIQUE realization (sigma, labels).
M'_ij = sum_{P in calT, S_i,P,C_j pairwise disjoint} lam_P det phi(S_i u P u C_j), phi generic.
A realization is a permutation sigma and labels P_i (allowed moves (i, sigma(i), P_i)).
If some label-count vector v has exactly one realization, its coefficient in det M' is a single
product of nonzero maximal minors, so det M' != 0 (char 2 or not).
Strategy: random integer class weights c, minimise sum c(P_i), then test uniqueness.
Usage: py uniqmono.py tries file.json ..."""
import sys, json, random
from collections import Counter
from ortools.sat.python import cp_model
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from monotest import moves

def solve(mv, m, ncls, cost=None, fix=None, forbid=None, tl=30):
    M = cp_model.CpModel(); x = {e: M.NewBoolVar("") for e in mv}
    for i in range(m):
        M.AddExactlyOne([x[e] for e in mv if e[0] == i])
        M.AddExactlyOne([x[e] for e in mv if e[1] == i])
    if fix is not None:
        for t in range(ncls): M.Add(sum(x[e] for e in mv if e[2] == t) == fix[t])
    if forbid is not None:
        M.Add(sum(x[e] for e in forbid) <= len(forbid) - 1)
    if cost is not None:
        M.Minimize(sum(cost[e[2]] * x[e] for e in mv))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = 4
    st = s.Solve(M)
    if st == cp_model.INFEASIBLE: return "INF", None
    if st == cp_model.OPTIMAL or (st == cp_model.FEASIBLE and cost is None):
        return "OK", [e for e in mv if s.BooleanValue(x[e])]
    return "UNK", None

def find_unique(fam, tries, rng):
    mv, T, cls = moves(fam); m = len(fam); ncls = len(cls)
    for t in range(tries):
        cost = [rng.randint(1, 10 ** 6) for _ in range(ncls)]
        st, sol = solve(mv, m, ncls, cost=cost)
        if st != "OK": continue
        v = Counter(e[2] for e in sol); fix = [v[t2] for t2 in range(ncls)]
        st2, _ = solve(mv, m, ncls, fix=fix, forbid=sol)
        if st2 == "INF":
            return dict(found=True, tries=t + 1, nontrivial=sum(1 for e in sol if e[0] != e[1] or sorted(cls[e[2]]) != sorted(T[e[0]])))
    return dict(found=False, tries=tries)

if __name__ == "__main__":
    tries = int(sys.argv[1]); rng = random.Random(7)
    for fn in sys.argv[2:]:
        d = json.load(open(fn)); fams = d["families"] if "families" in d else [dict(family=d["family"])]
        tally = Counter()
        for k, ent in enumerate(fams):
            r = find_unique(ent["family"], tries, rng); tally[r["found"]] += 1
            used = len(set().union(*[set(A) | set(B) for A, B in ent["family"]]))
            print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=k, m=len(ent["family"]), used=used, **r)), flush=True)
        print("TALLY", fn.replace("\\", "/").split("/")[-1], dict(tally), flush=True)
