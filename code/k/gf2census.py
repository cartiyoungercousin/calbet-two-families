"""GF(2) census of D' (beta = 1, a' = 1_Z): per orientation, does some Z ⊆ K give det_GF2 M_0 = 1?
usage: gf2census.py file stride offset out.jsonl"""
import sys, json
from gf2m0 import Fam, good_Z
fn, S, O, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
with open(out, "w") as fo:
    for ln, line in enumerate(open(fn)):
        if ln % S != O: continue
        d = json.loads(line); fam = Fam(d["family"])
        bad = [x for x in fam.X if good_Z(fam, x) is None]
        fo.write(json.dumps(dict(name=d["name"], a=d["a"], b=d["b"], m=fam.m, nx=len(fam.X), bad=bad)) + "\n"); fo.flush()
