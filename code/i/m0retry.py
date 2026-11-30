"""Retry the census_d failures: single-w0 M_0 with 6 fresh draws; full M_0 (generic a', m0test)."""
import json, random, os
from icommon import *
from m0single import M0w
from m0test import M0
fails = [json.loads(l)["name"] for l in open(os.path.join(IHERE, "logs", "census_d_sat.jsonl")) if json.loads(l)["m0"] is None]
fams = {n: (it, a, b) for n, it, a, b in load_sat()}
rng = random.Random(11)
for name in fails:
    items, a, b = fams[name]; s = S(items); pm = partner_map(s)
    single = [(x, w0) for x in range(s.N) for w0 in range(s.N) if w0 not in (x, pm[x])
              and any(gf.det(M0w(s, items, x, pm[x], w0, rng)) for _ in range(6))]
    full = [x for x in range(s.N) if any(gf.det(M0(s, items, x, pm[x], rng)[0]) for _ in range(4))]
    print(name, a, b, s.m, "single", single[:5], "full-a' x ok", full, flush=True)
