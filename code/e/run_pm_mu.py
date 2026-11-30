"""Parallel driver: pm_mu.stats on every PM family (|X| = n+1, U = X, T a perfect matching)."""
import sys, json, glob, os
from multiprocessing import Pool
from ecommon import *
import pm_mu


def job(f):
    name, a, b, items = f
    r = pm_mu.stats(items); r.update(name=name, a=a, b=b, m=len(items)); return r


if __name__ == "__main__":
    out = sys.argv[1]; fams = []
    for s in sys.argv[2:]:
        for f in load(s):
            F, X, U, Ts = info(f[3])
            if pc(X) == f[1] + f[2] - 1 and U == X and len(Ts) * 2 == pc(X): fams.append(f)
    with Pool(11) as P, open(out, "w") as fo:
        for r in P.imap_unordered(job, fams, chunksize=4):
            fo.write(json.dumps(r) + "\n"); fo.flush()
    R = [json.loads(l) for l in open(out)]
    print(json.dumps(dict(families=len(R), no_good=sum(r["good"] == 0 for r in R), R2=sum(r["R2"] for r in R),
                          R1=sum(r["R1"] for r in R), min_frac=min(r["good"] / r["tot"] for r in R))))
