"""Theorem D' census: for EVERY orientation x (partner x'), is det M_0(x) != 0 (generic a', beta;
up to 3 draws)?  Usage: py census_full.py sat|free|<sat-jsonl> out.jsonl"""
import sys, os, json, random
from multiprocessing import Pool
from icommon import *
from m0test import M0


def one(args):
    name, items, a, b, seed = args
    rng = random.Random(seed); s = S(items); pm = partner_map(s)
    okx = [x for x in range(s.N) if any(gf.det(M0(s, items, x, pm[x], rng)[0]) for _ in range(3))]
    return dict(name=name, a=a, b=b, m=s.m, sat=saturated(s), nx=s.N, okx=len(okx), bad=[x for x in range(s.N) if x not in okx])


def free_fams():
    out = []
    for w in ["pm", "cex", "pmnodisj", os.path.join(IHERE, "..", "g", "data", "adv_pm_only.jsonl")]:
        for name, items, a, b in load_set(w):
            s = S(items)
            if is_pm(s) and not saturated(s):
                out.append((name, items, a, b))
    return out


if __name__ == "__main__":
    which, outp = sys.argv[1], sys.argv[2]
    if which == "sat":
        fams = load_sat()
    elif which == "free":
        fams = free_fams()
    else:
        import icommon
        icommon.SAT = which; fams = icommon.load_sat()
    jobs = [(n, it, a, b, k) for k, (n, it, a, b) in enumerate(fams)]
    from collections import Counter
    c = Counter()
    with open(outp, "w") as fo, Pool(int(os.environ.get("NW", "8"))) as P:
        for r in P.imap_unordered(one, jobs, chunksize=8):
            fo.write(json.dumps(r) + "\n"); fo.flush()
            c["fams"] += 1; c["all_x"] += r["okx"] == r["nx"]; c["some_x"] += r["okx"] > 0
    print(which, dict(c))
