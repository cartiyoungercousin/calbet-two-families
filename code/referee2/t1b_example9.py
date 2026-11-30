"""Item 1: Example 9 of the external note (a=3, b=4): validity, arcs, diagonal version impossible, order 1<2<0 works."""
import json, random, itertools
import numpy as np
import gf, rlib, cert
rng = random.Random(2)
items = [([4, 1, 2], [1, 2, 3, 5]), ([5, 4, 6], [4, 6, 1, 3]), ([3, 0, 4], [0, 4, 2, 5])]
F = rlib.Fam(items, 3, 4)
res = dict(valid=rlib.valid_literal(F))
res["arcs"] = {f"{i}{j}": sorted(F.A[i] & F.B[j]) for (i, j) in rlib.arcs(F)}
# diagonal: all arcs backward in some sense -> require (c) for all i != j: impossible by the note's argument
reqall = set()
for (i, j) in rlib.arcs(F):
    W = F.A[i] & F.B[j]
    for Q in itertools.combinations(sorted(F.A[i]), 2):
        if W <= set(Q):
            reqall.add(frozenset(Q))
found_diag = False
for d in (2, 4):
    for _ in range(300):
        phib = cert.place(F.X, reqall, d, set(), rng, first=[4])
        if cert.check_abc(F, phib, d, reqall)[0]:
            found_diag = True
res["diagonal_found"] = found_diag
pos = {1: 0, 2: 1, 0: 2}
req = cert.zero_pairs(F, pos)
res["req_order_120"] = sorted(sorted(q) for q in req)
ok = None
for _ in range(300):
    phib = cert.place(F.X, req, 4, set(), rng)
    if cert.check_abc(F, phib, 4, req)[0]:
        tri, dg, M = cert.end_to_end(F, phib, 4, pos, rng)
        ok = (tri, dg); break
res["order_120_d4"] = ok
print(json.dumps(res)); open("logs/t1b_example9.json", "w").write(json.dumps(res))
