"""Item 6: agent H.
(a) Pascal inequality phi(a,b) >= phi(a-1,b) + phi(a,b-1) and the MD_k sum bound, 2 <= a,b <= 30, k <= 8;
    plus the MD_k type claim on random deletions (D_i in S_i, E_i in C_i keeps A_i & B_i = T_i).
(b) Theorem H1: for every family tested and every n-set K containing U, if the 'outside order' digraph
    (c -> s for c in C_j - K, s in S_j - K) is acyclic then D_K is acyclic
    (D_K: i -> j iff |A_i & B_j| <= 2 and (A_i & B_j) - K nonempty).  Also O1 = case e = 1.
(c) Lemma M: grow every stored/generated excess core on its own ground set; the superfamily must stay
    valid, non-restricted, not O1, not Theorem U, merge-free and splitter-free (the conditions that
    are cheap to test exactly; SD / XS by the restriction argument, checked by hand).
(d) survivors: shape claims (|U| = n, T a perfect matching of U, 2 outside points, D_U has a 2-cycle).
usage: t7_h.py SEED GROW_SECS_PER_CORE"""
import sys, random, json, time, os
from itertools import combinations
from r3lib import *
from fenum import all_items

seed = int(sys.argv[1]); gsec = float(sys.argv[2])
rng = random.Random(seed)
out = {}


def phi(a, b):
    return 0 if a <= 1 or b <= 1 else f_ab(a, b)


bad = 0; bad2 = 0
for a in range(2, 31):
    for b in range(2, 31):
        if phi(a, b) < phi(a - 1, b) + phi(a, b - 1):
            bad += 1
        for k in range(1, 9):
            s = sum(C(k, p) * phi(a - p, b - k + p) for p in range(k + 1))
            if s > phi(a, b):
                bad2 += 1
out["pascal_fail"] = bad; out["mdk_sum_fail"] = bad2

H = os.path.join(CAL, "h", "data")
sets = {}
for fn in ("cores_excess.jsonl", "gen_cores_run1.jsonl", "gen_cores_run2.jsonl", "survivors.jsonl"):
    sets[fn] = load_jsonl(os.path.join(H, fn), key="items")


def DK_arcs(fam, K):
    arcs = []
    for i, (Ai, _) in enumerate(fam.items):
        for j, (_, Bj) in enumerate(fam.items):
            if i != j:
                W = Ai & Bj
                if pc(W) <= 2 and (W & ~K):
                    arcs.append((i, j))
    return arcs


def order_acyclic(fam, K):
    outs = el(fam.X & ~K); idx = {p: t for t, p in enumerate(outs)}
    arcs = set()
    for A, B in fam.items:
        Sx = el((A & ~B) & ~K); Cx = el((B & ~A) & ~K)
        for c in Cx:
            for s in Sx:
                arcs.add((idx[c], idx[s]))
    return acyclic(len(outs), list(arcs)) is not None


def is_restricted(fam):
    return fam.N == fam.n


def is_O1(fam):
    return fam.N == fam.n + 1 and fam.U != fam.X


def is_U(fam):
    return all((fam.U & ~(A | B)) == 0 for A, B in fam.items)


def merge_free(fam):
    nonU = el(fam.X & ~fam.U)
    for x, y in combinations(nonU, 2):
        if not any(((A | B) >> x) & 1 and ((A | B) >> y) & 1 for A, B in fam.items):
            return False
    return True


def splitter_free(fam):
    return not any(all(((A | B) >> x) & 1 for A, B in fam.items) for x in el(fam.X & ~fam.U))


# (b) H1 on H's data plus random excess families
h1 = dict(fams=0, K_tested=0, order_ok=0, implication_fail=0, families_H1=0, o1_cases=0, o1_fail=0)
pool = []
for fn, L in sets.items():
    pool += [(nm, norm(it)) for nm, it in L]
for t in range(150):
    a, b = rng.choice([(4, 4), (4, 5), (5, 5)]); n = a + b - 2; N = n + rng.choice([1, 2, 3])
    its = all_items(a, b, N); rng.shuffle(its)
    fam = []
    for it in its[:2500]:
        if valid_literal(fam + [it]):
            fam.append(it)
    pool.append((f"random{t}", norm(fam)))
for nm, it in pool:
    fam = Fam(it)
    if pc(fam.U) > fam.n or fam.N <= fam.n:
        continue
    h1["fams"] += 1
    rest = el(fam.X & ~fam.U)
    any_h1 = False
    for extra in combinations(rest, fam.n - pc(fam.U)):
        K = fam.U | bm(extra)
        h1["K_tested"] += 1
        if order_acyclic(fam, K):
            h1["order_ok"] += 1; any_h1 = True
            if acyclic(fam.m, DK_arcs(fam, K)) is None:
                h1["implication_fail"] += 1
            if fam.N == fam.n + 1:
                h1["o1_cases"] += 1
        elif fam.N == fam.n + 1:
            h1["o1_fail"] += 1          # e = 1 must always satisfy the order condition
    h1["families_H1"] += any_h1
out["H1"] = h1

# (c) Lemma M growth
lm = dict(cores=0, grown=0, added_items=0, violations=0, start_violations=0, max_m={})
t0 = time.time()
for fn in ("cores_excess.jsonl", "gen_cores_run1.jsonl", "gen_cores_run2.jsonl"):
    for nm, it in sets[fn]:
        it = norm(it); fam = Fam(it)
        conds = lambda F_: (not is_restricted(F_) and not is_O1(F_) and not is_U(F_) and merge_free(F_)
                            and splitter_free(F_))
        lm["cores"] += 1
        if not (valid_literal(it) and conds(fam)):
            lm["start_violations"] += 1; continue
        N = fam.N
        items = [x for x in all_items(fam.a, fam.b, N) if x not in set(it)]
        rng.shuffle(items)
        cur = list(it); tt = time.time()
        for x in items:
            if time.time() - tt > gsec:
                break
            if valid_literal(cur + [x]):
                cur.append(x)
        F2 = Fam(cur)
        lm["added_items"] += len(cur) - len(it)
        if len(cur) > len(it):
            lm["grown"] += 1
        assert F2.X == fam.X
        if not conds(F2):
            lm["violations"] += 1
        key = f"{fam.a},{fam.b},e{fam.N - fam.n}"
        lm["max_m"][key] = max(lm["max_m"].get(key, 0), F2.m)
lm["secs"] = round(time.time() - t0, 1)
out["lemmaM"] = lm

# (d) survivors
sv = []
for nm, it in sets["survivors.jsonl"]:
    it = norm(it); fam = Fam(it)
    adj = fam.tadj()
    pmU = all(len(adj[u]) == 1 for u in el(fam.U))
    arcs = DK_arcs(fam, fam.U) if pc(fam.U) == fam.n else []
    two = any((j, i) in set(arcs) for (i, j) in arcs)
    sv.append(dict(name=nm, valid=valid_literal(it), a=fam.a, b=fam.b, m=fam.m, e=fam.N - fam.n,
                   U=pc(fam.U), n=fam.n, T_pm_of_U=pmU, DU_acyclic=acyclic(fam.m, arcs) is not None,
                   DU_2cycle=two, over_f=fam.m > f_ab(fam.a, fam.b)))
out["survivors"] = sv
print(json.dumps(out))
