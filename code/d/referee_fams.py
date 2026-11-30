"""Run the agent-D tests on the referee's generated families (t3_theorems.generated(seed)):
(1) N1-U: every K containing U (inside the support) gives det N_K != 0 (|U| <= n);
(2) union rule with dummies: some maximal union of T-pairs gives det N_K != 0."""
import sys, json
from itertools import combinations
from common import *
import t3_theorems
from test_union import job as union_job
seed = int(sys.argv[1])
fams = [f for f in t3_theorems.generated(seed)]
tot = okU = nU = nonres = uok = 0
for name, a, b, items in fams:
    n = a + b - 2; F = Fam(items); X = F.X(); U = F.U()
    if pc(X) == n: continue
    nonres += 1
    if pc(U) <= n:
        nU += 1
        okU += all(detNK(items, U | bits(add), 5) for add in combinations(elems(X & ~U), n - pc(U)))
    uok += union_job((name, a, b, items))["ok"] > 0
print(json.dumps(dict(seed=seed, families=len(fams), nonrestricted=nonres, U_le_n=nU, allK_supU_ok=okU, union_rule_ok=uok)))
