"""Recheck orientations x with det M_0(x) = 0 (census_full_free): 10 fresh draws; and generic det
on F_P (pair-star cycle space) for that P."""
import json, os, random
from icommon import *
from m0test import M0
from census_full import free_fams
import pmsc
bad = {}
for l in open(os.path.join(IHERE, "logs", "census_full_free.jsonl")):
    r = json.loads(l)
    if r["bad"]:
        bad[r["name"]] = r["bad"]
rng = random.Random(3)
for name, items, a, b in free_fams():
    if name not in bad:
        continue
    s = S(items); pm = partner_map(s)
    for x in bad[name]:
        m0 = any(gf.det(M0(s, items, x, pm[x], rng)[0]) for _ in range(10))
        G, v = pmsc.build_h(s, pmsc.star(x, pm[x], s.N) + pmsc.star(pm[x], x, s.N), rng)
        fp = gf.det(M_of(s, G, v)) != 0
        hard = M0(s, items, x, pm[x], rng)[1]
        print(name, a, b, s.m, "x", x, "M0 ok after 10 draws", m0, "F_P generic det != 0", fp, dict(hard))
