"""Exhaustive small families (own enumerator) + the per-family battery.
mode 'all' : every valid family on [N] containing item 0 (S_N is transitive on items, so every
             isomorphism class is met), N = n+1.
mode 'pm'  : every valid family whose T-pairs lie in the fixed perfect matching {01, 23, ...} of [N]
             (no symmetry reduction: every minimal item is tried), U = X filtered afterwards.
usage: t5_exh.py MODE a b CAP_SECS SEED"""
import sys, random, json, time
from r3lib import *
from fenum import all_items, enum_families
from famtests import test_family

mode, a, b, cap, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
n = a + b - 2; N = n + 1
rng = random.Random(seed)
if mode == "all":
    items = all_items(a, b, N)
    firsts = [0]
else:
    assert N % 2 == 0
    PM = {bm((2 * k, 2 * k + 1)) for k in range(N // 2)}
    items = all_items(a, b, N, keep=lambda A, B: (A & B) in PM)
    firsts = list(range(len(items)))
agg = {"mode": mode, "a": a, "b": b, "N": N, "items": len(items), "families": 0, "max_m": 0,
       "over_f": 0, "timeout": False}
t0 = time.time()
per_first = cap / len(firsts)
for fi in firsts:
    if time.time() - t0 > cap:
        agg["timeout"] = True; break
    gen = enum_families(items, first=fi, maxsize=f_ab(a, b) + 1, cap_secs=per_first if mode == "pm" else cap)
    for fam_idx in gen:
        its = [items[i] for i in fam_idx]
        agg["families"] += 1
        agg["max_m"] = max(agg["max_m"], len(its))
        if len(its) > f_ab(a, b):
            agg["over_f"] += 1
        fam = Fam(its)
        if mode == "pm" and not fam.np1UX:
            continue
        if mode == "all" and not fam.np1UX and len(its) < 2:
            continue
        lit = (agg["families"] % 500 == 1)
        if not valid_literal(its):
            agg["FAIL_enum_invalid"] = agg.get("FAIL_enum_invalid", 0) + 1
            continue
        res = test_family(norm(its) if mode == "all" else its, rng, literal=lit)
        for k, v in res.items():
            agg[k] = agg.get(k, 0) + v
        if "SAT_NO_E_FOUND" in res or any(k.startswith("FAIL") for k in res):
            agg.setdefault("examples", []).append([[el(A), el(B)] for A, B in its])
    st = getattr(enum_families, "last_state", {})
    if st.get("timeout"):
        agg["timeout"] = True
agg["secs"] = round(time.time() - t0, 1)
if "examples" in agg:
    agg["examples"] = agg["examples"][:5]
print(json.dumps(agg))
