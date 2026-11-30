"""Run the triangular-symplectic solver (tri.py) on family sets.
Usage: py run_tri.py out.jsonl budget_s SET [SET ...]
SET = 'priority' | 'stored' | path to a jsonl/json file with families."""
import sys, json, random
from multiprocessing import Pool
from common import *
import tri

PRIORITY = ["data/greedy_a4_b4_N8_s1_e0.json#1", "data/greedy_a5_b5_N10_s14_e0.json#0",
            "data/greedy_a4_b4_N8_s11_e0.json#17"] + [f"c/data/mdense_a4_b4_N9_m5.json#{t}" for t in range(12)]


def load(sets):
    stored = load_all()
    byname = {f[0]: f for f in stored}
    out = []
    for s in sets:
        if s == "priority":
            out += [byname[k] for k in PRIORITY if k in byname]
        elif s == "stored":
            out += stored
        elif s.endswith(".json"):
            d = json.load(open(s))
            for t, r in enumerate(d["families"]):
                out.append((f"{s.split('/')[-1]}#{t}", r["a"], r["b"], [(bits(A), bits(B)) for A, B in r["family"]]))
        else:
            for t, l in enumerate(open(s)):
                r = json.loads(l)
                out.append((f"{s.replace(chr(92), '/').split('logs/')[-1]}#{t}", r["a"], r["b"],
                            [(bits(A), bits(B)) for A, B in r["family"]]))
    return out


def job(arg):
    name, a, b, items, budget = arg
    res = tri.solve(items, a, b, random.Random(hash(name) & 0xffffffff), budget_s=budget)
    fam = Fam(items)
    res.update(name=name, a=a, b=b, m=len(items), X=pc(fam.X()), U=pc(fam.U()))
    return res


if __name__ == "__main__":
    out, budget = sys.argv[1], float(sys.argv[2])
    fams = load(sys.argv[3:])
    with Pool(10) as P, open(out, "w") as fo:
        for r in P.imap_unordered(job, [f + (budget,) for f in fams]):
            fo.write(json.dumps(r) + "\n"); fo.flush()
    R = [json.loads(l) for l in open(out)]
    print("families", len(R), "certified", sum(r["ok"] for r in R),
          "diagonal", sum(r.get("diagonal", False) for r in R and [x for x in R if x["ok"]]),
          "end-to-end failures", sum(1 for r in R if "end_to_end_tri" in r and not r["ok"]))
    for r in R:
        if not r["ok"]:
            print("FAIL", {k: r[k] for k in r if k not in ("order",)})
