"""Test structural properties of cross moves (i,j,P), i != j, S_i,P,C_j pairwise disjoint.
D_i = {P in calT : P disjoint from S_i u C_i}.  P1a: P in D_i.  P1b: P in D_j."""
import sys, json
from collections import Counter
sys.path.insert(0, "c")
from monotest import moves
tot = Counter()
for fn in sys.argv[1:]:
    d = json.load(open(fn)); fams = d["families"] if "families" in d else [dict(family=d["family"])]
    for ent in fams:
        fam = ent["family"]; mv, T, cls = moves(fam)
        D = {}
        for (i, j, t) in mv:
            if i == j: D.setdefault(i, set()).add(t)
        for (i, j, t) in mv:
            if i == j: continue
            tot["cross"] += 1
            a_, b_ = t in D[i], t in D[j]
            tot["P1a"] += a_; tot["P1b"] += b_; tot["P1"] += (a_ or b_); tot["both"] += (a_ and b_)
print(dict(tot))
