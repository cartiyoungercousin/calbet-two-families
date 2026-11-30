"""Pure A-system recursion (agent E, Theorem A in CALBET_E.md).
An A-system is a list of (A, T) (bitmasks) with a dimension parameter dim.  Facts used:
 (P1) for i != j: S_j <= A_i  =>  A_i - S_j is not a T-pair   (implied by validity; inherited below)
 (RA) P1 and |U A_i| <= dim  =>  c_i independent in dimension dim   (Theorem R argument)
 (GL) x a point of U A_i in no T-pair: c-independence of {(A-x,T): x in A} and {(A,T): x notin A},
      both in dimension dim-1, implies c-independence in dimension dim.
Recursion: terminal if m <= 1 or RA; otherwise split at some non-T point.  Returns True if closed.
Usage: py arec.py SET [SET ...]"""
import sys, json
from multiprocessing import Pool
from ecommon import *


def P1(sys_):
    Ts = {T for A, T in sys_}
    for i, (Ai, Ti) in enumerate(sys_):
        for j, (Aj, Tj) in enumerate(sys_):
            if i == j: continue
            Sj = Aj & ~Tj
            if Sj & ~Ai == 0 and (Ai & ~Sj) in Ts: return False
    return True


def closes(sys_, dim, memo, stuck):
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
        if closes(s1, dim - 1, memo, stuck) and closes(s2, dim - 1, memo, stuck):
            res = True; break
    if not res and not (G & ~U): stuck.append((dim, len(sys_), pc(G)))
    memo[key] = res
    return res


def job(f):
    name, a, b, items = f
    sys_ = [(A, A & B) for A, B in items]
    assert P1(sys_), name
    stuck = []
    r = closes(sys_, a + b - 2, {}, stuck)
    G = 0
    for A, _ in sys_: G |= A
    return dict(name=name, m=len(items), closes=r, An=pc(G) <= a + b - 2, stuck=len(stuck))


if __name__ == "__main__":
    for s in sys.argv[1:]:
        fams = [f for f in load(s) if pc(info(f[3])[1]) > f[1] + f[2] - 2]
        with Pool(11) as P:
            R = P.map(job, fams, chunksize=8)
        print(s, json.dumps(dict(nonrestricted=len(R), thmAn=sum(r["An"] for r in R), recursion=sum(r["closes"] for r in R))), flush=True)
