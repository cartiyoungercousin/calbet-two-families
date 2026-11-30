"""Lemma L0 check: u in K isolated in T_K and t_u > r_u  ==>  det N_K == 0 identically."""
import sys, json, random, warnings
warnings.filterwarnings("ignore")
from collections import Counter
from llib import *
rng = random.Random(5)
agg = Counter()
for p in sys.argv[1:]:
    for l in open(p):
        r = json.loads(l)
        fam = Fam([(bm(A), bm(B)) for A, B in r["items"]])
        t = Counter(); rr = Counter()
        for A, B in fam.items:
            for u in el(A & B): t[u] += 1
            for u in el(fam.Xm & ~(A | B)): rr[u] += 1
        for K, O in nsets(fam):
            iso = [u for u in el(K) if not any(((P >> u) & 1) and (P & ~(1 << u) & K) for P in fam.Tset)]
            pred = any(t[u] > rr[u] for u in iso)
            ok = NK_det(fam, K, rng) != 0
            agg[("iso" if iso else "isofree", "L0pred0" if pred else "-", "NKok" if ok else "NK0")] += 1
            if pred and ok:
                print("VIOLATION", p, O)
for k in sorted(agg): print(k, agg[k])
