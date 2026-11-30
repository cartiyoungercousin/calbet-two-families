"""Pfaffian obstruction to the triangular symplectic criterion (Prop. 4) for families on |X| = n+1
points (n+1 even) with U = X.  Every arc (i,j) has W = A_i & B_j a non-T pair (singletons are
invalid when U = X), so condition (c) for an order says G_W = 0 for the backward arcs, where
G = Gram matrix of phibar (alternating, rank <= n < |X|, hence Pf G = 0).  Pf G = sum over perfect
matchings of X avoiding Z of prod G_e; the T-matching term is nonzero by (a) when calT is a perfect
matching, so another perfect matching must avoid Z.

Forced zeros: a pair e is in Z for EVERY order if the arcs labelled e contain a directed cycle.
If K_X minus the forced pairs has calT as its only perfect matching, Prop. 4 fails for every order.
More generally we compute, by exact search over orders restricted to the cyclic structure, ...
here: report forced pairs and the perfect matchings of K_X minus forced pairs."""
import json, sys
from common import *
from supU_survey import comps


def perfect_matchings(vs, allowed):
    if not vs:
        yield []
        return
    v = vs[0]
    for u in vs[1:]:
        if frozenset((u, v)) in allowed:
            rest = [w for w in vs if w not in (u, v)]
            for pm in perfect_matchings(rest, allowed):
                yield [(v, u)] + pm


def analyse(items):
    fam = Fam(items); X = elems(fam.X()); Ts = fam.Tset(); m = len(items)
    lab = {}
    for i, (A, _) in enumerate(items):
        for j, (_, B) in enumerate(items):
            W = A & B
            if i != j and pc(W) == 2:
                lab.setdefault(W, []).append((i, j))
    forced = set()
    for W, arcs in lab.items():
        if comps(m, arcs):
            forced.add(W)
    allowed = set(frozenset((u, v)) for u in X for v in X if u < v and bits((u, v)) not in forced)
    pms = list(perfect_matchings(X, allowed))
    return dict(m=m, X=len(X), arc_pairs=len(lab), forced=len(forced), pm_count=len(pms),
                only_T=(len(pms) == 1 and set(bits(e) for e in pms[0]) == Ts))


if __name__ == "__main__":
    for f in sys.argv[1:]:
        d = json.load(open(f)) if f.endswith(".json") else None
        recs = d["families"] if d else [json.loads(l) for l in open(f)]
        for t, r in enumerate(recs):
            items = [(bits(A), bits(B)) for A, B in r["family"]]
            res = analyse(items)
            print(json.dumps(dict(file=f.replace(chr(92), "/").split("/")[-1], idx=t, a=r["a"], b=r["b"], **res)))


def second_matching_test(items):
    """Necessary condition for Prop. 4 when |X| = n+1 even and calT is a perfect matching:
    some perfect matching mu != calT of X such that the arcs whose label (cross pair) lies in mu
    form an acyclic digraph.  Returns the number of such mu."""
    fam = Fam(items); X = elems(fam.X()); Ts = fam.Tset(); m = len(items)
    lab = {}
    for i, (A, _) in enumerate(items):
        for j, (_, B) in enumerate(items):
            W = A & B
            if i != j and pc(W) == 2:
                lab.setdefault(W, []).append((i, j))
    allp = set(frozenset((u, v)) for u in X for v in X if u < v)
    good = 0; total = 0
    for mu in perfect_matchings(X, allp):
        mb = set(bits(e) for e in mu)
        if mb == Ts: continue
        total += 1
        arcs = [a for e in mb for a in lab.get(e, [])]
        if not comps(m, arcs): good += 1
    return good, total
