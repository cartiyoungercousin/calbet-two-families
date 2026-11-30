"""Agent H: certificate battery for cores: Theorem O / O' (+ SCC blocks; C's thmO.block_ok2),
Proposition E solver (E's propE, end-to-end verified), MD_2 reduction.
Usage: py battery.py IN.jsonl OUT.jsonl [propE_budget_s] [nproc]"""
import os, sys, json, random, time
HH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HH, "..", "f"))
from fcommon import *
sys.path.insert(0, os.path.join(HH, "..", "c"))
import thmO
import propE
import md


def thmO_scc(items, n):
    P = [(frozenset(elems(A)), frozenset(elems(B))) for A, B in items]; m = len(P)
    whole = thmO.block_ok2(P, list(range(m)), n)
    if whole: return "whole:" + whole
    adj = [[j for j in range(m) if j != i and len(P[i][0] & P[j][1]) <= 2] for i in range(m)]
    comps = thmO.sccs(m, adj)
    res = [thmO.block_ok2(P, C, n) for C in comps]
    if all(r is not None for r in res): return "scc"
    return None


def one(args):
    name, a, b, items, budget, do_md = args
    n = a + b - 2; t0 = time.time()
    rec = dict(name=name, a=a, b=b, m=len(items), X=pc(X_of(items)), U=pc(U_of(items)))
    rec["thmO"] = thmO_scc(items, n)
    r = propE.solve(items, a, b, random.Random(len(items)), budget_s=budget)
    rec["propE"] = bool(r.get("ok")); rec["d"] = r.get("d")
    if do_md:
        p = md.solve(items, 2)
        rec["MD2"] = p is not None
        if p is not None: assert md.check(p, a, b, 2)
    rec["secs"] = round(time.time() - t0, 1)
    return rec


if __name__ == "__main__":
    from multiprocessing import Pool
    inp, out = sys.argv[1], sys.argv[2]
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 30
    npr = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    jobs = []
    for l in open(inp):
        c = json.loads(l)
        if "items" not in c: continue
        it = [(bits(A), bits(B)) for A, B in c["items"]]
        a, b = c["a"], c["b"]
        it, a, b = norm_type(it, a, b)
        jobs.append((c.get("name", "gen%d" % len(jobs)), a, b, it, budget, len(it) <= 60))
    from collections import Counter
    agg = Counter()
    with Pool(npr) as P, open(out, "w") as fo:
        for r in P.imap_unordered(one, jobs):
            fo.write(json.dumps(r) + "\n"); fo.flush()
            agg[(bool(r["thmO"]), r["propE"], r.get("MD2"))] += 1
            print(r, flush=True)
    print("(thmO, propE, MD2):", dict(agg))
