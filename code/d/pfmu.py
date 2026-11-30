"""Matching-directed orders for Prop. 4 on |X| = n+1, U = X, calT a perfect matching.
Pf G = 0 is forced (rank G <= n < |X|), so a second perfect matching mu must survive the zero
pattern; choose mu with acyclic mu-labelled arcs, take the order = a random topological order of
those arcs (all other arcs arbitrary), then run pfsolve.try_order (Pfaffian completion + checks +
end-to-end meet matrix)."""
import sys, json, random, time
from common import *
from pfobs import perfect_matchings
from supU_survey import comps
import pfsolve


def topo(m, arcs, rng):
    indeg = [0] * m; out = [[] for _ in range(m)]
    for i, j in arcs:
        out[i].append(j); indeg[j] += 1
    ready = [i for i in range(m) if indeg[i] == 0]; order = []
    while ready:
        rng.shuffle(ready); v = ready.pop(); order.append(v)
        for w in out[v]:
            indeg[w] -= 1
            if indeg[w] == 0: ready.append(w)
    return order if len(order) == m else None


def solve_mu(items, a, b, rng, budget):
    fam = Fam(items); X = elems(fam.X()); Ts = fam.Tset(); m = len(items)
    lab = {}
    for i, (A, _) in enumerate(items):
        for j, (_, B) in enumerate(items):
            W = A & B
            if i != j and pc(W) == 2: lab.setdefault(W, []).append((i, j))
    allp = set(frozenset((u, v)) for u in X for v in X if u < v)
    goods = []
    for mu in perfect_matchings(X, allp):
        mb = set(bits(e) for e in mu)
        if mb == Ts: continue
        arcs = [x for e in mb for x in lab.get(e, [])]
        if not comps(m, arcs): goods.append(arcs)
    t0 = time.time(); k = 0
    while goods and time.time() - t0 < budget:
        arcs = rng.choice(goods); k += 1
        order = topo(m, arcs, rng)
        r = pfsolve.try_order(items, a, b, order, rng)
        if r is not None:
            r.pop("order", None); r.update(tries=k, good_mu=len(goods), sec=round(time.time() - t0, 2)); return r
    return dict(ok=False, tries=k, good_mu=len(goods), sec=round(time.time() - t0, 2))


if __name__ == "__main__":
    src = sys.argv[1]; budget = float(sys.argv[2])
    recs = json.load(open(src))["families"] if src.endswith(".json") else [json.loads(l) for l in open(src)]
    for t, r in enumerate(recs):
        items = [(bits(A), bits(B)) for A, B in r["family"]]
        print(json.dumps(dict(idx=t, a=r["a"], b=r["b"], m=len(items), **solve_mu(items, r["a"], r["b"], random.Random(t), budget))), flush=True)
