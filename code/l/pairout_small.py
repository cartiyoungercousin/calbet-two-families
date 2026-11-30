"""Random maximal and non-maximal PM e=2 families at small types: does every / some pair-out work?"""
import sys, random, json, time, warnings
warnings.filterwarnings("ignore")
from collections import Counter
from llib import *
from gen_l import *
rng = random.Random(int(sys.argv[1])); secs = float(sys.argv[2]); out = open(sys.argv[3], "a")
types = [(3, 3), (3, 4), (3, 5), (4, 4), (4, 5), (4, 6), (5, 5), (3, 7), (5, 7)]
agg = Counter(); t0 = time.time()
while time.time() - t0 < secs:
    a, b = rng.choice(types); N = a + b
    if N % 2: continue
    cands = Cands(a, b, N, tgraph_edges(N, "pm", rng))
    lim = None if rng.random() < 0.5 else rng.randint(3, 40)
    items = greedy_family(a, b, N, rng, cands=cands, maximal=lim is None, limit=lim)
    fam = Fam(items)
    if fam.N != N or pc(fam.U) != N or fam.m < 2: continue
    okP = [NK_det(fam, fam.Xm & ~P, rng, tries=3) != 0 for P in fam.Tset]
    key = ((a, b), "all" if all(okP) else ("some" if any(okP) else "NONE"))
    agg[key] += 1
    if not all(okP):
        g = generic_det(fam, rng, tries=3)
        out.write(json.dumps({"a": a, "b": b, "m": fam.m, "okP": okP, "generic_nonzero": g != 0, "p6": p6_pair(items) is not None,
                              "T": [el(P) for P in fam.Tset], "items": [[el(A), el(B)] for A, B in items]}) + "\n"); out.flush()
for k in sorted(agg): print(k, agg[k])
