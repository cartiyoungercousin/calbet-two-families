"""Item 1: Theorems J5 (split-block reduction) and J4 (support certificates), regime alpha, e = 2.
Random regime-alpha families from my own generator (+ the stored regime-alpha e=2 cores).
 - J5: literal N_K entries on J vs the closed forms; non-J diagonal; det N_K = prod * det Delta.
 - J4: for every cyclic block and every (z, Sigma) satisfying the one-sided / tri hypothesis,
   the literal block at the proof's special point must be nonsingular (a refutation otherwise).
   Two-sided: a random sample of (Sigma_x, Sigma_y)."""
import random, sys, time, json
from itertools import combinations
from r4lib import *
from gen import graph_random, greedy_family
from jtools import *

args = sys.argv[1:]
seed = int(args[0]) if args else 1
budget = float(args[1]) if len(args) > 1 else 150
rng = random.Random(seed)
t0 = time.time()
stat = dict(fams=0, Ks=0, j5_entries=0, j5_bad=0, j5_det_bad=0, nonJ_bad=0, blocks=0,
            one_hyp=0, one_fail=0, one_nontri=0, tri_hyp=0, tri_fail=0, two_hyp=0, two_fail=0,
            blocks_one=0, blocks_tri=0, blocks_two=0, blocks_none=0, ctrl_fail=0, ctrl_tests=0,
            block_generic_zero=0)


def biased(a, b, N, K, Tg, rng):
    x, y = N - 2, N - 1
    def prop(rng):
        T = rng.choice(Tg)
        rest = [k for k in K if k not in T]
        rng.shuffle(rest)
        t = rng.random()
        if t < 0.4:
            S = [x] + rest[:a - 3]; C = [y] + rest[a - 3:a - 3 + b - 3]
        elif t < 0.8:
            S = [y] + rest[:a - 3]; C = [x] + rest[a - 3:a - 3 + b - 3]
        else:
            o = rng.choice([x, y])
            if rng.random() < .5:
                S = [o] + rest[:a - 3]; C = rest[a - 3:a - 3 + b - 2]
            else:
                S = rest[:a - 2]; C = [o] + rest[a - 2:a - 2 + b - 3]
        return frozenset(T) | frozenset(S), frozenset(T) | frozenset(C)
    return prop


def test_family(fam, K, rng, full_two=False):
    stat["Ks"] += 1
    g, p = point(fam, K, rng)
    N = NK(fam, K, g, p)
    form, nonJ, typ, xy = split_formulas(fam, K, g, p)
    J = sorted(typ)
    for (i, j), v in form.items():
        stat["j5_entries"] += 1
        if N[i][j] != v:
            stat["j5_bad"] += 1
    for i, v in nonJ.items():
        if N[i][i] != v:
            stat["nonJ_bad"] += 1
    # det factorisation
    D = det(N)
    pr = 1
    for i, v in nonJ.items():
        pr = mul(pr, v)
    Dl = det([[form[(i, j)] for j in J] for i in J]) if J else 1
    if D != mul(pr, Dl):
        stat["j5_det_bad"] += 1
    blocks, arcs = cyclic_blocks(fam, K)
    for C in blocks:
        assert set(C) <= set(J)
        stat["blocks"] += 1
        # generic block det
        sub = [[N[i][j] for j in C] for i in C]
        if det(sub) == 0:
            g2, p2 = point(fam, K, rng)
            N2 = NK(fam, K, g2, p2)
            if det([[N2[i][j] for j in C] for i in C]) == 0:
                stat["block_generic_zero"] += 1
        Ks = sorted(K)
        found = {"one": False, "tri": False, "two": False}
        for z in xy:
            for r in range(1, len(Ks) + 1):
                for Sig in combinations(Ks, r):
                    Sig = frozenset(Sig)
                    h1 = J4_cert_ok(fam, K, C, z, Sig, typ, xy, "one")
                    h2 = h1 or J4_cert_ok(fam, K, C, z, Sig, typ, xy, "tri")
                    if h1:
                        found["one"] = True
                        stat["one_hyp"] += 1
                        d, tri, dg = J4_special_det(fam, K, C, z, Sig, rng)
                        if d == 0:
                            d, tri, dg = J4_special_det(fam, K, C, z, Sig, rng)
                            if d == 0:
                                stat["one_fail"] += 1
                                print("J4 one-sided FAIL", fam.name, sorted(K), C, z, sorted(Sig), flush=True)
                        if not tri:
                            stat["one_nontri"] += 1
                    elif h2:
                        found["tri"] = True
                        stat["tri_hyp"] += 1
                        d, tri, dg = J4_special_det(fam, K, C, z, Sig, rng)
                        if d == 0:
                            d, tri, dg = J4_special_det(fam, K, C, z, Sig, rng)
                            if d == 0:
                                stat["tri_fail"] += 1
                                print("J4 tri FAIL", fam.name, sorted(K), C, z, sorted(Sig), flush=True)
                    else:
                        # control: (i) holds but (ii) fails -> how often is the special block singular?
                        if rng.random() < 0.02 and all(fam.R[i] & set(K) & Sig for i in C):
                            stat["ctrl_tests"] += 1
                            d, _, _ = J4_special_det(fam, K, C, z, Sig, rng)
                            if d == 0:
                                stat["ctrl_fail"] += 1
        # two-sided: random sample
        x, y = xy
        ntry = 400
        for _ in range(ntry):
            Sx = frozenset(k for k in Ks if rng.random() < 0.5)
            Sy = frozenset(k for k in Ks if rng.random() < 0.5)
            if J4_two_sided_ok(fam, K, C, Sx, Sy, typ, xy):
                found["two"] = True
                stat["two_hyp"] += 1
                g3, p3 = point(fam, K, rng, gsupp=set(fam.T[l] for l in C), psupp={x: Sx, y: Sy})
                N3 = NK(fam, K, g3, p3)
                if det([[N3[i][j] for j in C] for i in C]) == 0:
                    g3, p3 = point(fam, K, rng, gsupp=set(fam.T[l] for l in C), psupp={x: Sx, y: Sy})
                    N3 = NK(fam, K, g3, p3)
                    if det([[N3[i][j] for j in C] for i in C]) == 0:
                        stat["two_fail"] += 1
                        print("J4 two-sided FAIL", fam.name, C, sorted(Sx), sorted(Sy), flush=True)
        if found["one"]:
            stat["blocks_one"] += 1
        elif found["tri"]:
            stat["blocks_tri"] += 1
        elif found["two"]:
            stat["blocks_two"] += 1
        else:
            stat["blocks_none"] += 1


# stored regime-alpha e=2 cores first (seed 1 only)
if seed == 1:
    for tag, nm, fam in load_cores():
        if fam.N - fam.n == 2 and len(fam.U) <= fam.n:
            fam.name = tag
            for K in regime_alpha_K(fam):
                test_family(fam, K, rng)
            stat["fams"] += 1
    print("after stored cores:", json.dumps(stat), flush=True)

cfgs = [(3, 3), (3, 4), (4, 4), (4, 5), (5, 5), (4, 6), (5, 6)]
k = 0
while time.time() - t0 < budget:
    a, b = cfgs[k % len(cfgs)]
    k += 1
    n = a + b - 2
    N = n + 2
    K = list(range(n))
    usz = rng.choice([n, n, n - 1, n - 2]) if n >= 4 else n
    U = rng.sample(K, usz)
    if usz % 2 and rng.random() < 0.5:
        usz -= 1; U = U[:usz]
    kind = "pm" if (rng.random() < 0.6 and usz % 2 == 0) else "random"
    Tg = graph_random(U, rng, kind)
    fam = greedy_family(a, b, N, U, Tg, rng, tries=rng.choice([150, 400, 1500]),
                        bias=biased(a, b, N, K, Tg, rng))
    if fam is None or fam.N != N or len(fam.U) > n:
        continue
    fam.name = "rand%d_%d_%d" % (seed, a, b)
    Ks = regime_alpha_K(fam)
    any_cyc = False
    for KK in Ks[:3]:
        if cyclic_blocks(fam, KK)[0]:
            any_cyc = True
            test_family(fam, KK, rng)
    stat["fams"] += 1
print(json.dumps(stat))
print("secs %.0f" % (time.time() - t0))
