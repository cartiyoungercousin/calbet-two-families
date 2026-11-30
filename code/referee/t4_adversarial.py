"""Referee: adversarial tests.
(a) C1 claims validity is not needed: greedily grow INVALID families keeping the C1 digraph acyclic; try to beat g.
(b) quantifier control: families satisfying condition 2 only for k not in {i,j} exceed f.
(c) meet-form rank <= g on random (invalid) item sets (pure (G3)+Lemma R test).
(d) Theorem U: families forced to satisfy U subset of every Y_i, on larger ground sets; test the construction.
(e) Cor. O1: families on n+1 points with a non-T point; O' hypothesis must hold for K = X - x."""
import sys, json, random, time
from itertools import combinations
import rgf, rfam, rmat
from rfam import pc, elems, Fam
import t3_theorems as T3

rng = random.Random(777)
out = {}

# (a)
res = []
for a, b, N in [(3, 3, 4), (3, 3, 5), (3, 3, 6), (4, 4, 6), (4, 4, 7), (4, 4, 8), (3, 4, 6), (5, 5, 9)]:
    g = rfam.f_bound(a, b)
    n = a + b - 2
    best = 0
    t0 = time.time()
    for rep in range(6):
        items = []
        seen = set()
        for _ in range(3000 if a < 5 else 800):
            it = rfam.random_item(rng, a, b, N)
            if it in seen:
                continue
            fam = Fam(items + [it])
            if rmat.acyclic(fam.m, rmat.c1_arcs(fam)):
                items.append(it)
                seen.add(it)
        fam = Fam(items)
        if fam.m > best:
            best = fam.m
            bestfam = fam
    phi = rmat.random_phi(rng, N, n)
    lam = {P: rgf.rnd(rng) for P in bestfam.Tset()}
    Mp = rmat.Mprime(bestfam, a, b, phi, lam)
    res.append({"a": a, "b": b, "N": N, "g": g, "max_m_acyclic_C1_digraph": best,
                "valid": rfam.is_valid(bestfam), "rankMprime": rgf.rank(Mp), "sec": round(time.time() - t0, 1)})
out["a_C1_without_validity"] = res

# (b)
tri = Fam([(rfam.bits(e), rfam.bits(e)) for e in [(0, 1), (1, 2), (0, 2)]])
out["b_triangle"] = {"weak_valid": rfam.valid(tri, distinct_k_only=True), "valid": rfam.valid(tri), "m": 3,
                     "f(2,2)": rfam.f_bound(2, 2)}
weak = []
for a, b, N in [(3, 3, 5), (3, 3, 6), (4, 4, 7)]:
    best = 0
    for rep in range(4):
        items = []
        for _ in range(1500):
            it = rfam.random_item(rng, a, b, N)
            if it in items:
                continue
            if rfam.valid(Fam(items + [it]), distinct_k_only=True):
                items.append(it)
        best = max(best, len(items))
    weak.append({"a": a, "b": b, "N": N, "f": rfam.f_bound(a, b), "max_weak_found": best})
out["b_weak_condition_greedy"] = weak

# (c)
cres = []
for a, b, N, cnt in [(3, 3, 6, 30), (4, 4, 7, 40), (4, 4, 8, 40), (4, 5, 8, 50), (5, 5, 9, 70)]:
    items = list({rfam.random_item(rng, a, b, N) for _ in range(cnt)})
    fam = Fam(items)
    n = a + b - 2
    ctx = rmat.Ctx(fam, a, b, rmat.random_phi(rng, N, n))
    r = rgf.rank(ctx.M(rmat.random_F(rng, n)))
    cres.append({"a": a, "b": b, "N": N, "m": fam.m, "rankM": r, "g": rfam.f_bound(a, b)})
out["c_meet_rank_invalid"] = cres

# (d) Theorem U with forced U0
dres = []
for a, b, N, u0 in [(4, 4, 8, 4), (4, 4, 9, 5), (5, 5, 10, 5), (5, 5, 10, 6), (4, 5, 9, 4)]:
    n = a + b - 2
    for rep in range(3):
        U0 = rng.sample(range(N), u0)
        items, Ts, U = [], set(), 0
        for _ in range(6000):
            T = rng.sample(U0, 2)
            others = [x for x in range(N) if x not in T]
            restU = [x for x in U0 if x not in T]
            rest = [x for x in others if x not in restU]
            Y = restU + rng.sample(rest, n - u0)
            rng.shuffle(Y)
            S, C = Y[:a - 2], Y[a - 2:]
            it = (rfam.bits(T + S), rfam.bits(T + C))
            if it not in items and rfam.can_add(items, Ts, U, it):
                items.append(it)
                Ts.add(it[0] & it[1])
                U |= it[0] & it[1]
        rec = T3.analyse((f"forcedU_{a}_{b}_{N}_{u0}_{rep}", a, b, items, 4, rng.randrange(10 ** 6)))
        dres.append({k: rec.get(k) for k in ["name", "m", "f", "N_used", "U", "restricted", "valid", "thmU_hyp",
                                               "thmUstar_hyp", "thmU_construction", "rankM"]})
out["d_thmU_forced"] = dres

# (e) Cor O1 on n+1 points
eres = []
for a, b in [(3, 3), (4, 4), (4, 5), (5, 5)]:
    n = a + b - 2
    for rep in range(4):
        F = rfam.perturbed_extremal(rng, a, b, n + 1, rng.choice([2, 4, 8]))
        if pc(F.X()) != n + 1:
            F = rfam.greedy(rng, a, b, n + 1, tries=3000)
        if pc(F.X()) != n + 1 or F.U() == F.X():
            continue
        rec = T3.analyse((f"O1_{a}_{b}_{rep}", a, b, F.items, 2, rng.randrange(10 ** 6)))
        eres.append({k: rec.get(k) for k in ["name", "m", "f", "N_used", "U", "valid", "O1_hyp_holds", "rankM", "O"]})
out["e_cor_O1"] = eres
json.dump(out, sys.stdout, indent=1)
print()
