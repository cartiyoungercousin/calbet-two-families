"""For every stored non-restricted valid family and every n-subset K of its ground set, test
det N_K != 0 (GF(2^16), 3 random draws; nonzero => proved nonzero).  Also per SCC block.
Output: one JSON line per family (logs/allK.jsonl)."""
import sys, json, time
from itertools import combinations
from multiprocessing import Pool
from common import *


def job(arg):
    name, a, b, items = arg
    n = a + b - 2
    fam = Fam(items)
    X = fam.X(); U = fam.U()
    Xl = elems(X)
    blocks = [B for B in scc_blocks(items)]
    nontriv = [B for B in blocks if len(B) > 1]
    rec = dict(name=name, a=a, b=b, m=len(items), X=len(Xl), U=pc(U), blocks=[len(B) for B in nontriv])
    Ks = []
    t0 = time.time()
    for Kt in combinations(Xl, n):
        K = bits(Kt)
        whole = detNK(items, K, hash((name, K)) & 0xffffffff)
        blk = [detNK(items, K, 7 + (hash((name, K)) & 0xffff), idx=B) for B in nontriv]
        Ks.append(dict(out=elems(X & ~K), Uout=pc(U & ~K), ok=whole, blk=blk))
    rec["Ks"] = Ks
    rec["anyK"] = any(k["ok"] for k in Ks)
    rec["blockwise"] = all(any(k["blk"][t] for k in Ks) for t in range(len(nontriv)))
    if pc(U) <= n:
        sup = [k for k in Ks if k["Uout"] == 0]
        rec["K_supU"] = len(sup); rec["K_supU_ok"] = sum(k["ok"] for k in sup)
    rec["sec"] = round(time.time() - t0, 1)
    return rec


if __name__ == "__main__":
    out = sys.argv[1]
    fams = [f for f in load_all() if pc(Fam(f[3]).X()) > f[1] + f[2] - 2]
    fams.sort(key=lambda f: len(f[3]))
    with Pool(10) as P, open(out, "w") as fo:
        for rec in P.imap_unordered(job, fams):
            fo.write(json.dumps(rec) + "\n"); fo.flush()
