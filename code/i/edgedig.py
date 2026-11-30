"""Edge digraph test: Delta_mu has arc f -> e if some item has an in-arc labelled f and an out-arc
labelled e (f, e in mu).  Delta_mu acyclic => mu good.  Count families where some mu has acyclic
Delta_mu (restricted version) and the cruder version (f in B_i, e in A_i, no arc requirement)."""
import sys, random
from icommon import *
from collections import Counter, defaultdict
fams = load_sat(); random.Random(0).shuffle(fams)
agg = defaultdict(Counter)
for name, items, a, b in fams[:int(sys.argv[1])]:
    s = S(items)
    if s.N > 10:
        continue
    inl = [set() for _ in range(s.m)]; outl = [set() for _ in range(s.m)]
    for (i, j), (W, r) in s.arcs.items():
        outl[i].add(W); inl[j].add(W)
    mus = pms_avoiding(s.N, s.Ts)
    nr = nc = ng = 0
    for mu in mus:
        ms = set(mu); idx = {e: k for k, e in enumerate(mu)}
        arcs_r = set(); arcs_c = set()
        for i, (A, B) in enumerate(items):
            for f in mu:
                for e in mu:
                    if f in inl[i] and e in outl[i]:
                        arcs_r.add((idx[f], idx[e]))
                    if (f & B) == f and (e & A) == e:
                        arcs_c.add((idx[f], idx[e]))
        nr += is_acyclic(len(mu), list(arcs_r)); nc += is_acyclic(len(mu), list(arcs_c))
        ng += good_mu(s, mu)
    k = (a, b)
    agg[k]["fams"] += 1; agg[k]["some_good"] += ng > 0
    agg[k]["some_restricted"] += nr > 0; agg[k]["some_crude"] += nc > 0
    agg[k]["good"] += ng; agg[k]["restr"] += nr; agg[k]["crude"] += nc
for k in agg:
    print(k, dict(agg[k]))
