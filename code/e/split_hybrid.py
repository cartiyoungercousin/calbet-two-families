"""Hybrid certificate (agent E): ghost splitting (with B-exchange and merges) down to leaves; every
stuck leaf (no admissible splitter) is then certified by Proposition E (propE.solve, end-to-end
checked).  Since the leaf certificates prove c-independence (P_c) and the splitting lemma transfers
P_c upward, a closed tree certifies the family.  Usage: py split_hybrid.py out.jsonl budget SET [SET..]"""
import sys, json, random
from multiprocessing import Pool
from ecommon import *
import split, propE


def job(arg):
    name, a, b, items, budget = arg
    F, X, U, Ts = info(items)
    memo = {}; leaves = []
    closed = split.closes_cm(items, a, b, memo, leaves)
    out = dict(name=name, a=a, b=b, m=len(items), X=pc(X), U=pc(U), closed_trivially=closed)
    if closed:
        out.update(ok=True, leaves=0); return out
    # certify the root's best tree: simplest robust version -- certify EVERY stuck leaf found
    rng = random.Random(1); okl = 0; leaf_info = []
    for la, lb, lit in leaves:
        r = propE.solve(lit, la, lb, rng, budget_s=budget)
        okl += r["ok"]
        LF, LX, LU, LT = info(lit)
        leaf_info.append(dict(a=la, b=lb, m=len(lit), X=pc(LX), U=pc(LU), ok=r["ok"]))
    # re-run the recursion with certified leaves as terminals
    good = set((la, lb, frozenset(lit)) for (la, lb, lit), li in zip(leaves, leaf_info) if li["ok"])
    memo2 = {k: True for k in good}
    closed2 = split.closes_cm(items, a, b, memo2, [])
    out.update(ok=closed2, leaves=len(leaves), leaves_ok=okl, UeqX_leaves=sum(l["U"] == l["X"] for l in leaf_info))
    return out


if __name__ == "__main__":
    out, budget = sys.argv[1], float(sys.argv[2]); fams = []
    for s in sys.argv[3:]:
        fams += [f for f in load(s) if pc(info(f[3])[1]) > f[1] + f[2] - 2]
    with Pool(11) as P, open(out, "w") as fo:
        for r in P.imap_unordered(job, [f + (budget,) for f in fams], chunksize=1):
            fo.write(json.dumps(r) + "\n"); fo.flush()
    R = [json.loads(l) for l in open(out)]
    print(json.dumps(dict(families=len(R), trivially_closed=sum(r["closed_trivially"] for r in R),
                          certified=sum(r["ok"] for r in R))))
