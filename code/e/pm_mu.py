"""PM case (agent E, Theorem E-PM in CALBET_E.md): |X| = n+1, the T-graph a perfect matching of X.
Counts perfect matchings mu of X, DISJOINT from the T-matching, whose labelled arcs
{(i,j): A_i & B_j in mu} form an acyclic digraph ('good mu').  Such a mu gives an explicit Prop-4
certificate: G = Tutte matrix of T u mu with every alternating cycle balanced (prod_T = prod_mu).
Usage: py pm_mu.py SET [limit]"""
import sys, json
from ecommon import *


def matchings(pts, forbid):
    if not pts:
        yield []; return
    x = pts[0]
    for k in range(1, len(pts)):
        y = pts[k]
        e = (1 << x) | (1 << y)
        if e in forbid: continue
        rest = pts[1:k] + pts[k + 1:]
        for m in matchings(rest, forbid):
            yield [e] + m


def acyclic(m, arcs):
    indeg = [0] * m; adj = [[] for _ in range(m)]
    for i, j in arcs: adj[i].append(j); indeg[j] += 1
    st = [i for i in range(m) if indeg[i] == 0]; seen = 0
    while st:
        u = st.pop(); seen += 1
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0: st.append(v)
    return seen == m


def count(items, stop_at=None):
    F, X, U, Ts = info(items); m = len(items)
    lab = {}
    for i, (A, _) in enumerate(items):
        for j, (_, B) in enumerate(items):
            if i != j and pc(A & B) == 2: lab.setdefault(A & B, []).append((i, j))
    good = tot = 0; ex = None
    for mu in matchings(elems(X), Ts):
        tot += 1
        arcs = [ij for e in mu for ij in lab.get(e, [])]
        if acyclic(m, arcs):
            good += 1
            if ex is None: ex = mu
            if stop_at and good >= stop_at: break
    return good, tot, ex


if __name__ == "__main__":
    which = sys.argv[1]; limit = int(sys.argv[2]) if len(sys.argv) > 2 else None
    fams = load(which, limit); res = []; worst = None
    for name, a, b, items in fams:
        F, X, U, Ts = info(items)
        if not (pc(X) == a + b - 1 and U == X): continue
        g, t, ex = count(items)
        res.append((name, a, b, len(items), g, t))
        if worst is None or g / t < worst[4] / worst[5]: worst = res[-1]
    print(json.dumps(dict(set=which, families=len(res), zero_good=sum(1 for r in res if r[4] == 0), worst=worst)))


def stats(items):
    """good-mu statistics + rule checks: R2 (mu avoiding every arc label), R1 (min #labelled arcs)."""
    F, X, U, Ts = info(items); m = len(items)
    lab = {}
    for i, (A, _) in enumerate(items):
        for j, (_, B) in enumerate(items):
            if i != j and pc(A & B) == 2: lab.setdefault(A & B, []).append((i, j))
    good = tot = 0; R2 = False; best = None
    for mu in matchings(elems(X), Ts):
        tot += 1
        arcs = [ij for e in mu for ij in lab.get(e, [])]
        ok = acyclic(m, arcs)
        good += ok
        if not arcs: R2 = True
        if best is None or len(arcs) < best[0] or (len(arcs) == best[0] and ok and not best[1]):
            best = (len(arcs), ok)
    return dict(good=good, tot=tot, R2=R2, R1=best[1], minarcs=best[0])
