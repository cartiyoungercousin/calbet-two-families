"""Item 2: Proposition P6-det.  PM families, |X| = n+1, U = X, with a T-pair P = {x,x'} and o_P empty.
h = h_K + eps*g, g(x,w) = g(x',w) = a_w, g(P) = sum a.  Exact eps-polynomial of det H:
coefficients below |Pi| vanish and the eps^|Pi| coefficient = (sum a)^|Pi| det H_al'(h_K) det H_be'(h_K).
Control: the same identity tried on P with o_P nonempty (expected to fail sometimes)."""
import random, sys, time, json
from r4lib import *
from gen import graph_random, greedy_family
from itools import *

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 10
budget = float(sys.argv[2]) if len(sys.argv) > 2 else 150
rng = random.Random(seed)
t0 = time.time()
st = dict(fams=0, fams_with_oP_empty=0, tests=0, ok=0, bad=0, lowest_nonzero=0, ctrl_tests=0, ctrl_fail=0,
          split_valid=0, split_invalid=0)


def check(fam, P, x, control=False):
    xp = partner(fam, x)
    K = [w for w in fam.X if w not in P]
    cl = classes(fam, x)
    npi = sum(1 for i in cl if cl[i] == "Pi")
    hK = random_cycle_space(K, rng)
    av = {w: rnd(rng) for w in K}
    sa = 0
    for w in K:
        sa ^= av[w]
    def build(e):
        h = dict(hK)
        for w in K:
            h[pair(x, w)] = mul(e, av[w])
            h[pair(xp, w)] = mul(e, av[w])
        h[pair(x, xp)] = mul(e, sa)
        return h
    assert vertex_sums_zero(fam.X, build(rnd(rng)))
    poly = poly_in_eps(fam, build, fam.m, rng)
    al = [i for i in range(fam.m) if cl[i] == "al"]
    be = [i for i in range(fam.m) if cl[i] == "be"]
    dets = 1
    for cls, (dx, dxp) in ((al, (x, xp)), (be, (xp, x))):
        if not cls:
            continue
        sub = Fam([(fam.items[i][0] - {dx}, fam.items[i][1] - {dxp}) for i in cls])
        if not control:
            if valid(sub):
                st["split_valid"] += 1
            else:
                st["split_invalid"] += 1
        dets = mul(dets, det(H_matrix(sub, hK)))
    pre = 1
    for _ in range(npi):
        pre = mul(pre, sa)
    ok = all(poly[k] == 0 for k in range(npi)) and poly[npi] == mul(pre, dets)
    return ok, poly[npi] != 0


L = []
for rel in ("g/data/adv_pm_only.jsonl",):
    L += load_jsonl(rel, key="family")
rng.shuffle(L)
for nm, fam in L:
    if time.time() - t0 > budget:
        break
    if not (fam.N == fam.n + 1 and fam.U == set(fam.X)) or fam.m > 40:
        continue
    st["fams"] += 1
    found = False
    for P in fam.Tset:
        for x in sorted(P):
            cl = classes(fam, x)
            if all(c != "o" for c in cl.values()):
                found = True
                st["tests"] += 1
                ok, nz = check(fam, P, x)
                st["ok" if ok else "bad"] += 1
                st["lowest_nonzero"] += nz
                if not nz:
                    re = [check(fam, P, x)[1] for _ in range(4)]
                    cl2 = classes(fam, x)
                    print("lowest coefficient zero at first draw:", nm, sorted(P), x, "m", fam.m,
                          "|Pi|,|al|,|be| =", [sum(1 for c in cl2.values() if c == t) for t in ("Pi", "al", "be")],
                          "redraws nonzero:", re, flush=True)
                if not ok:
                    print("P6-det MISMATCH", nm, sorted(P), x, flush=True)
            elif st["ctrl_tests"] < st["tests"] + 5 and rng.random() < 0.1:
                st["ctrl_tests"] += 1
                # the split families are not defined from o items; drop them (only for control)
                try:
                    ok, nz = check(fam, P, x, control=True)
                except AssertionError:
                    continue
                st["ctrl_fail"] += not ok
    st["fams_with_oP_empty"] += found
print(json.dumps(st))
print("secs %.0f" % (time.time() - t0))
