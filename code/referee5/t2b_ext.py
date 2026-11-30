"""Extended (saturated, Hole-1) families in which D' fails at both orientations of one pair:
literal validity, all T present, saturation, det M_0(x) per orientation (own M_0, 6 draws)."""
import json, random, sys
from r5lib import *
from t2_conjK import numeric_fail
rng = random.Random(5)
for fn in ("k/data/dprime_fail_both_orient_5_8.jsonl", "k/data/dprime_fail_maxT_maxsplit_5_8.jsonl"):
    for line in open(os.path.join(CAL, fn)):
        d = json.loads(line)
        items = [(frozenset(A), frozenset(B)) for A, B in d["family"]]
        a, b = len(items[0][0]), len(items[0][1]); N = a + b - 1
        PMset = set(pm_of(N))
        fam = Fam(items)
        allT = all(any((A & B) == Q for A, B in items) for Q in PMset)
        cand = pm_candidates(a, b, N)
        sat = not any(c not in items and all(strong_ok(c[0], c[1], A, B, PMset) for A, B in items) for c in cand)
        fails = [x for x in range(N) if numeric_fail(items, x, N, rng, 6)]
        tP = {"%d-%d" % tuple(sorted(Q)): sum(1 for A, B in items if (A & B) == Q) for Q in PMset}
        print(json.dumps({"file": fn.split("/")[-1], "name": d.get("name"), "m": len(items), "valid": valid(fam),
                          "strong": strong_valid(items, PMset), "allT": allT, "saturated": sat,
                          "failing_orientations": fails, "t_P": tP, "f": f_ab(a, b)}))
# free pairs (non-T pairs labelling no arc): "saturated" in CALBET_G's sense = none
for fn in ("k/data/dprime_fail_both_orient_5_8.jsonl", "k/data/dprime_fail_maxT_maxsplit_5_8.jsonl"):
    for line in open(os.path.join(CAL, fn)):
        d = json.loads(line)
        items = [(frozenset(A), frozenset(B)) for A, B in d["family"]]
        N = len(items[0][0]) + len(items[0][1]) - 1
        labs = set(A & B2 for i, (A, B) in enumerate(items) for j, (A2, B2) in enumerate(items) if i != j and len(A & B2) == 2)
        free = [sorted(q) for q in combinations(range(N), 2) if frozenset(q) not in labs and frozenset(q) not in set(pm_of(N))]
        print(d.get("name"), "free pairs:", len(free))
