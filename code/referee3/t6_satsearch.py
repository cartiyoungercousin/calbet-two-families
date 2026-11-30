"""Adversarial search against Conjecture S (saturated perfect-matching families).
Random greedy maximal valid families on [N], N = n+1 even, with every T-pair in the fixed perfect matching
{01, 23, ...}; items are added in random order, then a few rounds of drop-and-regrow that prefer items
creating new arc labels.  Every saturated U = X family is tested: good disjoint mu, else a general Theorem C
set E, else flagged; generic det M is also evaluated (Lemma N evidence).
usage: t6_satsearch.py a b SECS SEED"""
import sys, random, json, time
from r3lib import *
from qs import free_pairs, good_disjoint_mu
from famtests import test_family
from fenum import all_items

a, b, secs, seed = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
n = a + b - 2; N = n + 1
assert N % 2 == 0
rng = random.Random(seed)
PM = {bm((2 * k, 2 * k + 1)) for k in range(N // 2)}
ITEMS = all_items(a, b, N, keep=lambda A, B: (A & B) in PM)


def can_add(fam, it):
    return valid_literal(fam + [it])


def grow(fam, pool):
    for it in pool:
        if it not in fam and can_add(fam, it):
            fam = fam + [it]
    return fam


def nfree(fam):
    return len(free_pairs(Fam(fam)))


agg = dict(a=a, b=b, N=N, items=len(ITEMS), runs=0, np1UX=0, saturated=0, sat_mu=0, sat_generalE=0,
           SAT_NO_E=0, lemmaN_zero=0, max_m=0, min_free_seen=10 ** 9, sizes_sat=[])
ex = []
t0 = time.time()
while time.time() - t0 < secs:
    pool = ITEMS[:]; rng.shuffle(pool)
    fam = grow([], pool)
    # local search: drop k items, regrow preferring label-creating items
    best = fam; bf = nfree(fam) if Fam(fam).np1UX else 10 ** 9
    for rnd_ in range(6):
        k = rng.randint(1, max(1, len(best) // 4))
        cur = rng.sample(best, len(best) - k)
        pool = ITEMS[:]; rng.shuffle(pool)
        cur = grow(cur, pool)
        F_ = Fam(cur)
        if F_.np1UX:
            nf = nfree(cur)
            if nf <= bf:
                best, bf = cur, nf
    fam = best
    agg["runs"] += 1
    F_ = Fam(fam)
    if not F_.np1UX:
        continue
    agg["np1UX"] += 1
    agg["max_m"] = max(agg["max_m"], F_.m)
    agg["min_free_seen"] = min(agg["min_free_seen"], bf)
    if bf == 0:
        agg["saturated"] += 1
        agg["sizes_sat"].append(F_.m)
        res = test_family(fam, rng, literal=False)
        if res.get("FAIL_lemmaN_generic_zero"):
            agg["lemmaN_zero"] += 1
        if res.get("SAT_NO_E_FOUND"):
            agg["SAT_NO_E"] += 1; ex.append([[el(A), el(B)] for A, B in fam])
        elif res.get("sat_no_disjoint_mu"):
            agg["sat_generalE"] += 1; ex.append([[el(A), el(B)] for A, B in fam])
        elif res.get("C_ok"):
            agg["sat_mu"] += 1
        for k, v in res.items():
            if k.startswith("FAIL"):
                agg[k] = agg.get(k, 0) + v
agg["sizes_sat"] = sorted(set(agg["sizes_sat"]))
agg["secs"] = round(time.time() - t0, 1)
agg["examples"] = ex[:3]
print(json.dumps(agg))
