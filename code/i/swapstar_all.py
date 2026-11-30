"""All saturated families: list of (x, s) for which the swapped star E(x,s) = star(x)-xs+x's is
acyclic.  logs/swapstar_all.jsonl"""
import json, os
from swapstar import *
out = open(os.path.join(HERE, "logs", "swapstar_all.jsonl"), "w")
for name, items, a, b in load_sat():
    s = S(items); pm = partner_map(s)
    good = [(x, sp) for x in range(s.N) for sp in range(s.N)
            if sp not in (x, pm[x]) and acyc(s, E_swap(s, x, sp, False))]
    out.write(json.dumps(dict(name=name, a=a, b=b, m=s.m, ngood=len(good), good=good[:20])) + "\n"); out.flush()
