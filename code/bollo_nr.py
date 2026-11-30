"""Max size of a Bollobas (s,t) system (S_i & B_i = 0, S_i & B_j != 0 for i != j) on [N]
that is NOT contained in an (s+t)-set: forced by requiring element N-1 to be used and
total support > s+t (we require >= 1 item containing N-1 and an item avoiding... see below).
Non-restricted <=> union of all S_i u B_i has > s+t elements.  We enforce |union| >= s+t+1
via indicator vars."""
import sys, json, time
from itertools import combinations
from ortools.sat.python import cp_model
s, t, N, tl = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
its = []
for S in combinations(range(N), s):
    rest = [x for x in range(N) if x not in S]
    for B in combinations(rest, t):
        its.append((sum(1 << x for x in S), sum(1 << x for x in B)))
M = cp_model.CpModel(); x = [M.NewBoolVar("") for _ in its]
for i in range(len(its)):
    for j in range(i + 1, len(its)):
        if its[i][0] & its[j][1] == 0 or its[j][0] & its[i][1] == 0:
            M.AddBoolOr([x[i].Not(), x[j].Not()])
used = [M.NewBoolVar("") for _ in range(N)]
for e in range(N):
    M.AddBoolOr([x[i] for i, (S, B) in enumerate(its) if (S | B) >> e & 1] + [used[e].Not()])
M.Add(sum(used) >= s + t + 1)
M.Maximize(sum(x))
sol = cp_model.CpSolver(); sol.parameters.max_time_in_seconds = tl; sol.parameters.num_workers = 6
t0 = time.time(); st = sol.Solve(M)
from math import comb
print(json.dumps(dict(s=s, t=t, N=N, items=len(its), status=sol.StatusName(st), obj=sol.ObjectiveValue(), bound=sol.BestObjectiveBound(),
                      full=comb(s + t, s), secs=round(time.time() - t0, 1))), flush=True)
