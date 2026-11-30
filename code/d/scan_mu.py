"""Scan perfect-matching families on n+1 points for the Pfaffian obstruction to Prop. 4:
no perfect matching mu != calT with acyclic mu-labelled arcs  =>  Prop. 4 fails for every order
(proof: rank G <= n < |X| forces Pf G = 0, and Pf G restricted to the allowed support would be the
single nonzero T-monomial).  Prints the minimum number of good mu per (a,b)."""
import json, glob, sys
from multiprocessing import Pool
from common import *
from pfobs import second_matching_test


def job(args):
    f, t, l = args
    r = json.loads(l)
    items = [(bits(A), bits(B)) for A, B in r["family"]]
    g, tot = second_matching_test(items)
    return (f, t, r["a"], r["b"], len(items), g, tot)


if __name__ == "__main__":
    jobs = []
    for f in sorted(glob.glob("logs/pm_*.jsonl")):
        if "12" in f: continue
        for t, l in enumerate(open(f)):
            if t >= int(sys.argv[1]): break
            jobs.append((f.replace(chr(92), "/").split("/")[-1], t, l))
    best = {}
    with Pool(10) as P:
        for f, t, a, b, m, g, tot in P.imap_unordered(job, jobs, chunksize=4):
            k = (a, b)
            if k not in best or g < best[k][0]: best[k] = (g, tot, m, f, t)
    for k in sorted(best): print(k, "min good mu", best[k])
