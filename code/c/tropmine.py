"""Mine N = n+1 families: for each core K (= some Y_i), is the nested weighting robust for ALL sigma
(H above)?  Report core features to look for a choice rule.  Usage: py tropmine.py draws file ..."""
import sys, json, random
from collections import Counter
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from tropnest import verdict, config
rng = random.Random(12); draws = int(sys.argv[1]); stats = Counter()
for fn in sys.argv[2:]:
    d = json.load(open(fn)); a, b = d["a"], d["b"]; n = a + b - 2
    for k, ent in enumerate(d["families"] if "families" in d else [dict(family=d["family"])]):
        P = [(frozenset(A), frozenset(B)) for A, B in ent["family"]]; X = sorted(set().union(*[A | B for A, B in P]))
        if len(X) != n + 1: continue
        Tset = set(A & B for A, B in P); U = set().union(*Tset); Ys = Counter(A | B for A, B in P)
        rows = []
        for K in Ys:
            x = next(y for y in X if y not in K)
            allok = all(all(verdict(P, n, *config(P, n, X, sorted(K), {x: s}, [x], "above", rng)) == "UNIQUE" for _ in range(draws)) for s in sorted(K))
            anyok = any(verdict(P, n, *config(P, n, X, sorted(K), {x: s}, [x], "above", rng)) == "UNIQUE" for s in sorted(K))
            tin = sum(1 for T in Tset if T <= K)
            rows.append(dict(ok=allok, anyok=anyok, mult=Ys[K], tin=tin, xU=x in U, xT=sum(1 for T in Tset if x in T),
                             items_with_x=sum(1 for A, B in P if x in A | B)))
        best_tin = max(r["tin"] for r in rows); best_mult = max(r["mult"] for r in rows)
        rule_tin = [r for r in rows if r["tin"] == best_tin]; rule_mult = [r for r in rows if r["mult"] == best_mult]
        rule_x = min(rows, key=lambda r: (r["items_with_x"], -r["tin"]))
        rule_xT = [r for r in rows if not r["xU"]]
        stats["fams"] += 1
        stats["some_core_ok"] += any(r["ok"] for r in rows)
        stats["some_core_anyok"] += any(r["anyok"] for r in rows)
        stats["all_cores_ok"] += all(r["ok"] for r in rows)
        stats["maxTin_all_ok"] += all(r["ok"] for r in rule_tin)
        stats["maxMult_all_ok"] += all(r["ok"] for r in rule_mult)
        stats["min_items_with_x_ok"] += rule_x["ok"]
        stats["x_notin_U_cores_exist"] += bool(rule_xT)
        stats["x_notin_U_all_ok"] += bool(rule_xT) and all(r["ok"] for r in rule_xT)
        print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=k, m=len(P), cores=[(r["ok"], r["mult"], r["tin"], r["xU"], r["xT"], r["items_with_x"]) for r in rows])), flush=True)
print("STATS", dict(stats), flush=True)
