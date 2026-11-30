import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam
from gf2m0 import partner_map
from pi1rp import counts
for ln, line in enumerate(open(sys.argv[1])):
    if ln >= int(sys.argv[2]): break
    d = json.loads(line); fam = Fam(d["family"]); pm = partner_map(fam); seen = set()
    for x in fam.X:
        P = frozenset((x, pm[x]))
        if P in seen: continue
        seen.add(P)
        for p in [i for i in range(fam.m) if fam.T[i] == P]:
            keep = [i for i in range(fam.m) if fam.T[i] != P or i == p]
            sub = Fam([fam.items[i] for i in keep]); pp = keep.index(p)
            (rp,) = sub.R[pp]; K = [w for w in sub.X if w not in P]
            c1 = counts(sub, x, pp); c2 = counts(sub, pm[x], pp)
            if c1[rp] % 2 and c2[rp] % 2:
                lab = lambda w: ("r" if w == rp else ("R" if w == pm[rp] else ("s" if w in sub.S[pp] else "c")))
                v1 = " ".join(f"{lab(w)}{w}:{(1 + c1[w]) % 2}" for w in K)
                v2 = " ".join(f"{lab(w)}{w}:{(1 + c2[w]) % 2}" for w in K)
                print(d["name"], "| x:", v1, "| x':", v2)
