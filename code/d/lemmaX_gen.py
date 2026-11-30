"""Lemma X' and Theorem O-Y0 coverage on the generated hard families (logs/hard_*.jsonl)."""
import json, glob, sys
from itertools import combinations
from multiprocessing import Pool
from common import *
from lemmaX import certX
from thmOY0 import check


def job(r):
    a, b = r["a"], r["b"]; n = a + b - 2
    items = [(bits(A), bits(B)) for A, B in r["family"]]
    fam = Fam(items); X = fam.X(); U = fam.U(); Ts = fam.Tset()
    x = y0 = False
    for add in combinations(elems(X & ~U), n - pc(U)):
        K = U | bits(add)
        if not x and (certX(items, K, X, a, b, Ts, U, "B") or certX(items, K, X, a, b, Ts, U, "A")): x = True
        if not y0:
            O = elems(X & ~K)
            for k in range(1, len(O) + 1):
                for Y0 in combinations(O, k):
                    cs = check(items, K, U, bits(Y0))
                    if cs is not None and not cs: y0 = True; break
                if y0: break
        if x and y0: break
    return dict(cfg=f"{a}_{b}_{r['N']}", Ueq=pc(U) == n, X=x, Y0=y0)


if __name__ == "__main__":
    recs = [json.loads(l) for f in sorted(glob.glob("logs/hard_*.jsonl")) for l in open(f)]
    from collections import Counter
    c = Counter()
    with Pool(10) as P:
        for o in P.imap_unordered(job, recs, chunksize=20):
            c[(o["cfg"], "U=n" if o["Ueq"] else "U<n", "X" if o["X"] else "-", "Y0" if o["Y0"] else "-")] += 1
    for k in sorted(c): print(k, c[k])
