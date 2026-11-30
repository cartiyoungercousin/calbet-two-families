"""Item 3: minimal A-system showing that rule (i) of Theorem A needs |A| <= N."""
import json, random
import numpy as np
import gf, rlib
rng = random.Random(4)
sysA = [({0, 1, 2}, {0, 1}), ({0, 1, 3}, {0, 1})]
N = 3
best = 0
for _ in range(5):
    phi = {x: gf.rndvec(N, rng) for x in range(4)}
    C = rlib.cvecs([A for A, T in sysA], phi, rlib.alt_rand(N, rng), N)
    best = max(best, gf.rank(np.array(C)))
# branches at ghost x=2: {({0,1},{0,1})} in dim 2 (fine), {({0,1,3},{0,1})} in dim 2 (oversize: c = 0)
phi = {x: gf.rndvec(2, rng) for x in range(4)}
c_over = rlib.cvecs([{0, 1, 3}], phi, rlib.alt_rand(2, rng), 2)[0]
r = dict(system=[[sorted(A), sorted(T)] for A, T in sysA], N=N, P1=True, crank=best, m=2,
         oversize_branch_c_is_zero=(c_over is None or not np.asarray(c_over).any()))
print(json.dumps(r)); open("logs/t3c_minimal.json", "w").write(json.dumps(r))
