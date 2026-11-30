"""Sanity check of Corollary D2 (Prop. 4 with d = 2, all non-U points ghosts): if the arcs (i,j)
with A_i & B_j inside U form an acyclic digraph then |I| <= C(n-2, a-2) (rank of iota_F for a
rank-2 form F).  Counts families satisfying the hypothesis and checks the bound."""
import json, glob
from math import comb
from common import *
from supU_survey import comps
fams = [(f[1], f[2], f[3]) for f in load_all()]
for fn in glob.glob("logs/hard_*.jsonl") + glob.glob("logs/sample/np1_*.jsonl"):
    for l in open(fn):
        r = json.loads(l); fams.append((r["a"], r["b"], [(bits(A), bits(B)) for A, B in r["family"]]))
hyp = viol = 0
for a, b, items in fams:
    U = Fam(items).U(); m = len(items)
    arcs = [(i, j) for i in range(m) for j in range(m) if i != j and pc(items[i][0] & items[j][1]) <= 2
            and (items[i][0] & items[j][1] & ~U) == 0]
    if not comps(m, arcs):
        hyp += 1
        viol += m > comb(a + b - 4, a - 2)
print("families", len(fams), "hypothesis holds", hyp, "bound violations", viol)
