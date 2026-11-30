"""Run the c-form ghost-splitting recursion with B-exchange (split.closes_c) on family sets.
Usage: py split_c.py SET [SET ..]"""
import sys, json
from multiprocessing import Pool
from ecommon import *
import split


def job(f):
    name, a, b, items = f
    st = {}
    r = split.closes_c(items, a, b, {}, st)
    F, X, U, Ts = info(items)
    return dict(name=name, a=a, b=b, m=len(items), X=pc(X), U=pc(U), closes=r, splits=st.get("splits", 0))


if __name__ == "__main__":
    for s in sys.argv[1:]:
        fams = [f for f in load(s) if pc(info(f[3])[1]) > f[1] + f[2] - 2]
        with Pool(11) as P:
            R = P.map(job, fams, chunksize=4)
        print(s, json.dumps(dict(nonrestricted=len(R), closes=sum(r["closes"] for r in R),
                                 UeqX=sum(r["U"] == r["X"] for r in R),
                                 closes_given_UltX=sum(r["closes"] for r in R if r["U"] < r["X"]),
                                 UltX=sum(r["U"] < r["X"] for r in R))), flush=True)
