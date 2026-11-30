import os, json, random, warnings
warnings.filterwarnings("ignore")
from llib import *
from battery2 import isofree
from collections import Counter
rng = random.Random(3)
CAL = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
for ln, l in enumerate(open(os.path.join(CAL, "h/data/gen_cores_run2.jsonl"))):
    r = json.loads(l); items = [(bm(A), bm(B)) for A, B in r["items"]]
    fam = Fam(items)
    if fam.m != 66 or pc(fam.U) != 10: continue
    print("gen2 line", ln, "m", fam.m, "T", [el(P) for P in fam.Tset], "nonU", el(fam.Xm & ~fam.U), "generic", generic_det(fam, rng) != 0)
    t = Counter(); rr = Counter()
    for A, B in items:
        for u in el(A & B): t[u] += 1
        for u in el(fam.Xm & ~(A | B)): rr[u] += 1
    for K, O in nsets(fam):
        ok = NK_det(fam, K, rng, tries=3) != 0
        if ok or isofree(fam, K):
            print("  O", O, "isofree", isofree(fam, K), "ok", ok)
    print("t", dict(t), "r", dict(rr))
