"""A-system recursion with an extra proved terminal: the A-only coordinate fold (foldA, skew form).
Fold on an A-system: pi: ground -> [dim] injective on every A_i such that the bad relation
  bad(i,j) <=> pi(A_i) = pi(S_j) u pi(T_k) for some k   is acyclic.
Usage: py arec2.py SET [SET ...]"""
import sys, json
from multiprocessing import Pool
from ecommon import *
import arec, foldA


def fold_ok(sys_, dim):
    # foldA works on (A,B) items with a,b; emulate: b = dim - a + 2, B = T (only A and T are used)
    a = pc(sys_[0][0]); b = dim - a + 2
    items = [(A, T) for A, T in sys_]
    try:
        r = foldA.solve(items, a, b, symmetric=False, timeout=20)
    except ValueError:
        return False
    if r["ok"]:
        assert foldA.verify(items, a, b, r["pi"])
    return bool(r["ok"])


def closes(sys_, dim, memo):
    key = (dim, frozenset(sys_))
    if key in memo: return memo[key]
    if len(sys_) <= 1:
        memo[key] = True; return True
    G = 0; U = 0
    for A, T in sys_: G |= A; U |= T
    if pc(G) <= dim:
        memo[key] = True; return True
    res = False
    for x in elems(G & ~U):
        s1 = [(A & ~(1 << x), T) for A, T in sys_ if (A >> x) & 1]
        s2 = [(A, T) for A, T in sys_ if not (A >> x) & 1]
        if closes(s1, dim - 1, memo) and closes(s2, dim - 1, memo):
            res = True; break
    if not res:
        res = fold_ok(sys_, dim)
    memo[key] = res
    return res


def job(f):
    name, a, b, items = f
    sys_ = [(A, A & B) for A, B in items]
    return dict(name=name, closes=closes(sys_, a + b - 2, {}))


if __name__ == "__main__":
    for s in sys.argv[1:]:
        fams = [f for f in load(s) if pc(info(f[3])[1]) > f[1] + f[2] - 2]
        with Pool(11) as P:
            R = P.map(job, fams, chunksize=4)
        print(s, json.dumps(dict(nonrestricted=len(R), recursion_plus_fold=sum(r["closes"] for r in R))), flush=True)
