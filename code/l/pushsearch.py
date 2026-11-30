"""Search push-out orders (Lemma L8 chain) for a VALID F* (bound-level e -> e-1 reduction,
generalising T-merge).  For each family: every y, 300 random orders (plus greedy R-first orders)."""
import sys, json, random
from collections import Counter
from llib import *
from shift import pushout
from tmerge import tmerge_pairs
rng = random.Random(13); agg = Counter()
lim = int(sys.argv[1])
for p in sys.argv[2:]:
    for k, l in enumerate(open(p)):
        if k >= lim: break
        r = json.loads(l)
        items = [(bm(A), bm(B)) for A, B in r["items"]]
        fam = Fam(items)
        found = False
        for y in fam.X:
            others = [u for u in fam.X if u != y]
            for tr in range(300):
                order = others[:]; rng.shuffle(order)
                st = pushout(items, y, order)
                if len(set(st)) == len(st) and all(pc(A & B) == 2 for A, B in st) and valid(st):
                    found = True; break
            if found: break
        agg[(p.split('/')[-1], "valid push-out" if found else "none", "Tmerge" if tmerge_pairs(items) else "-")] += 1
for kk in sorted(agg): print(kk, agg[kk])
