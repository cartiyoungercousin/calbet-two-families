"""For every saturated family: number of disjoint mu, number of good ones.  logs/allgood.jsonl"""
import json, os
from icommon import *
out = open(os.path.join(HERE, "logs", "allgood.jsonl"), "w")
cache = {}
for name, items, a, b in load_sat():
    s = S(items)
    mus = pms_avoiding(s.N, s.Ts)
    g = sum(good_mu(s, mu) for mu in mus)
    out.write(json.dumps(dict(name=name, a=a, b=b, m=s.m, mus=len(mus), good=g)) + "\n"); out.flush()
