"""Theorem D census.  For each PM family (|X| = n+1, U = X, T-graph a perfect matching):
  wf   : some (x, w0) with no a-arc at all (no arc labelled {x,w0} from x' in B to x' in A)
  acyc : some (x, w0) with D0(x, w0) acyclic
  m0   : some (x, w0) with det M_0(x, w0) != 0 (generic beta, two random draws)
Usage: py census_d.py sat|free out.jsonl   (free = the non-saturated PM families)"""
import sys, os, json, random
from multiprocessing import Pool
from icommon import *
from crit0 import hard_classes, D0_arcs
from m0single import M0w


def one(args):
    name, items, a, b, seed = args
    rng = random.Random(seed); s = S(items); pm = partner_map(s)
    wf = acy = m0 = None
    for x in range(s.N):
        xp = pm[x]; cl = hard_classes(s, items, x, xp)
        for w0 in range(s.N):
            if w0 in (x, xp):
                continue
            ar = D0_arcs(s, items, x, xp, w0, cl)
            ex0 = (1 << x) | (1 << w0)
            na = sum(1 for (i, j) in ar if s.arcs[(i, j)][0] == ex0)
            if wf is None and na == 0:
                wf = (x, w0)
            if acy is None and is_acyclic(s.m, ar):
                acy = (x, w0)
            if m0 is None and (gf.det(M0w(s, items, x, xp, w0, rng)) or gf.det(M0w(s, items, x, xp, w0, rng))):
                m0 = (x, w0)
        if wf and acy and m0:
            break
    return dict(name=name, a=a, b=b, m=s.m, sat=saturated(s), wf=wf, acyc=acy, m0=m0)


if __name__ == "__main__":
    which, outp = sys.argv[1], sys.argv[2]
    if which == "sat":
        fams = load_sat()
    else:
        fams = []
        for w in ["pm", "cex", "pmnodisj", os.path.join(IHERE, "..", "g", "data", "adv_pm_only.jsonl")]:
            for name, items, a, b in load_set(w):
                s = S(items)
                if is_pm(s) and not saturated(s):
                    fams.append((name, items, a, b))
    jobs = [(n, it, a, b, k) for k, (n, it, a, b) in enumerate(fams)]
    from collections import Counter
    c = Counter()
    with open(outp, "w") as fo, Pool(int(os.environ.get("NW", "8"))) as P:
        for r in P.imap_unordered(one, jobs, chunksize=8):
            fo.write(json.dumps(r) + "\n"); fo.flush()
            c["fams"] += 1; c["wf"] += r["wf"] is not None; c["acyc"] += r["acyc"] is not None; c["m0"] += r["m0"] is not None
    print(which, dict(c))
