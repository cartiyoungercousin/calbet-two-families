"""Stress families with m > C(n-2, a-2): re-check validity (referee rfam.valid), the stress property
Y_0 & U = T_0, and certify with Proposition E (end-to-end).  Saves data/stress_exceed.json."""
import json, glob, random
from math import comb
from ecommon import *
import gen_stress_util as gs
import propE

out = []
for f in sorted(glob.glob("logs/stress_*.jsonl")):
    for t, l in enumerate(open(f)):
        r = json.loads(l)
        if r["m"] <= r["d2bound"]: continue
        items = [(bits(A), bits(B)) for A, B in r["family"]]
        assert rfam.valid(Fam(items)) and gs.stress_ok(items)
        res = propE.solve(items, r["a"], r["b"], random.Random(1), budget_s=30)
        out.append(dict(src=f.replace("\\", "/").split("/")[-1] + f"#{t}", a=r["a"], b=r["b"], m=r["m"],
                        d2bound=r["d2bound"], f=r["f"], X=r["X"], U=r["U"], propE_ok=res["ok"], d=res.get("d"),
                        ghosts=res.get("ghosts"), family=r["family"]))
        print({k: v for k, v in out[-1].items() if k != "family"})
json.dump(out, open("data/stress_exceed.json", "w"))
