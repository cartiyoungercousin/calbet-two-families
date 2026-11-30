"""Item 4, Theorem P6.
(a) identity f(a,b) = C(n-2, a-2) + 2 f(a-1, b-1) for 3 <= a <= b <= 60 (and the note's (i), (ii));
(b) P6 classes re-checked on every family of the stored sets that has a split T-pair;
(c) random families forced to have P = {0,1} in split position (random greedy from the allowed items on
    N = n+1 and n+2 points), with the three classes re-checked;
(d) controls: drop the hypothesis (allow one item with p in S_i, q in S_i) and see the deleted classes
    become invalid or the counting break.
usage: t4_p6.py SEED NRANDOM"""
import sys, random, json, time
from r3lib import *
from famtests import p6_check
from fenum import all_items

seed = int(sys.argv[1]); NR = int(sys.argv[2])
rng = random.Random(seed)
out = {}
# (a)
bad = 0; cnt = 0
for a in range(3, 61):
    for b in range(a, 61):
        n = a + b - 2; cnt += 1
        if f_ab(a, b) != C(n - 2, a - 2) + 2 * f_ab(a - 1, b - 1):
            bad += 1
        if b > a and f_ab(a, b) != f_ab(a - 1, b) + f_ab(a, b - 1):
            bad += 1
        if b == a and f_ab(a, a) != 2 * f_ab(a - 1, a) + 2 ** (a - 2):
            bad += 1
out["identity_cases"] = cnt; out["identity_fail"] = bad
# (b) stored sets
t0 = time.time()
tot = {}
for S in ("np1", "pm", "fcores", "hcores", "cex", "pmnodisj"):
    fams = load(S)
    k = dict(fams=0, split=0, fails=0)
    for nm, it in fams:
        fam = Fam(it)
        k["fams"] += 1
        ns, fl = p6_check(fam)
        if ns:
            k["split"] += 1
        if fl:
            k["fails"] += 1
        if S == "fcores":
            key = "pm" if fam.is_pm() else ("np1UX_nonpm" if fam.np1UX else "other")
            k["split_" + key] = k.get("split_" + key, 0) + (1 if ns else 0)
            k["n_" + key] = k.get("n_" + key, 0) + 1
    tot[S] = k
out["stored"] = tot
out["stored_secs"] = round(time.time() - t0, 1)


# (c) random forced split families
def greedy(items, rng):
    rng.shuffle(items)
    fam = []
    for it in items:
        cand = fam + [it]
        if valid_literal(cand):
            fam = cand
    return fam


rr = dict(fams=0, fails=0, max_ratio=0.0, by_type={})
for t in range(NR):
    a = rng.choice([3, 4, 5]); b = rng.choice([x for x in (4, 5, 6) if x >= a])
    n = a + b - 2; N = n + rng.choice([1, 2])
    P = 0b11
    def keep(A, B):
        S = A & ~B; Cc = B & ~A
        return (A & B) == P or ((S & 1) and (Cc & 2)) or ((S & 2) and (Cc & 1))
    its = all_items(a, b, N, keep=keep)
    if len(its) > 3000:
        its = rng.sample(its, 3000)
    fam_items = greedy(its, rng)
    fam = Fam(fam_items)
    ns, fl = p6_check(fam)
    rr["fams"] += 1
    if fl:
        rr["fails"] += 1
    if ns == 0:
        rr["no_T_eq_P_item"] = rr.get("no_T_eq_P_item", 0) + (0 if P in set(fam.Tset) else 1)
        rr["split_absent_with_P_present"] = rr.get("split_absent_with_P_present", 0) + (1 if P in set(fam.Tset) else 0)
    key = f"{a},{b},{N}"
    d = rr["by_type"].setdefault(key, [0, 0])
    d[0] += 1; d[1] = max(d[1], fam.m)
    rr["max_ratio"] = max(rr["max_ratio"], fam.m / f_ab(a, b))
out["random_split"] = rr
# (d) control: hypothesis needed -- items with p in S_i and q in S_i make the "delete p from A, q from B"
# step meaningless (q not in B_i); count how often the naive class (delete p from A_i, q from B_i where possible)
# is invalid in random unconstrained families containing such items
ctl = dict(tested=0, broken=0)
for t in range(min(NR, 200)):
    a, b = 4, 5; n = 7; N = 8
    its = all_items(a, b, N)
    fam_items = greedy(rng.sample(its, 1500), rng)
    fam = Fam(fam_items)
    for P in fam.Tset:
        p, q = el(P)
        cls = [i for i, (A, B) in enumerate(fam.items) if (A >> p) & 1 and not (B >> p) & 1 and fam.T[i] != P]
        if len(cls) < 2:
            continue
        new = [(fam.items[i][0] & ~(1 << p), fam.items[i][1] & ~(1 << q)) for i in cls]
        ctl["tested"] += 1
        if any(pc(B) != b - 1 for A, B in new) or not valid_literal(new):
            ctl["broken"] += 1
        break
out["control_without_hypothesis"] = ctl
print(json.dumps(out))
