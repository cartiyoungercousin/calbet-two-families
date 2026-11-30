"""|Pi|=1: parity vectors N^x(w), N^{x'}(w) (beta = 1).  Look for identities."""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam
from collections import Counter
from gf2m0 import partner_map
from pi1anat import exc_counts
fn, lim = sys.argv[1], int(sys.argv[2])
stat = Counter(); n = 0
for ln, line in enumerate(open(fn)):
    if ln >= lim: break
    fam = Fam(json.loads(line)["family"]); pm = partner_map(fam); seen = set()
    for x in fam.X:
        P = frozenset((x, pm[x]))
        if P in seen: continue
        seen.add(P)
        for p in [i for i in range(fam.m) if fam.T[i] == P]:
            keep = [i for i in range(fam.m) if fam.T[i] != P or i == p]
            sub = Fam([fam.items[i] for i in keep]); pp = keep.index(p)
            c1, _ = exc_counts(sub, x, pp); c2, _ = exc_counts(sub, pm[x], pp)
            (rp,) = sub.R[pp]; rb = pm[rp]
            n += 1
            for w in sub.X:
                if w in P: continue
                typ = "rp" if w == rp else ("rbar" if w == rb else ("S" if w in sub.S[pp] else "C"))
                stat[(typ, (c1[w] + c2[w]) % 2)] += 1
            tot1 = sum(c1[w] for w in sub.X if w not in P); tot2 = sum(c2[w] for w in sub.X if w not in P)
            stat[("tot", (tot1 + tot2) % 2)] += 1
print(n, sorted(stat.items()))
