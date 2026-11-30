"""Agent F: shrinking decompositions (bound-level reduction, Lemma SD in CALBET_F.md).

A shrinking decomposition of a valid family (A_i,B_i)_{i in I} is a partition I = I1 + I2 with points
s_i in S_i (i in I1) and c_i in C_i (i in I2) such that
   F1 = {(A_i - s_i, B_i) : i in I1}  is valid of type (a-1, b)   and
   F2 = {(A_i, B_i - c_i) : i in I2}  is valid of type (a, b-1).
CONSERVATIVE test (mode 'full'): validity of F1, F2 is checked against the down-set of the WHOLE 𝒯,
which implies validity w.r.t. their own (smaller) down-sets.  Then the constraints are pairwise:
   i in I1 with s:  Bad1(i,s) = {j != i : (A_i - s) & B_j in down(𝒯)}  must lie in I2,
   i in I2 with c:  Bad2(i,c) = {j != i : A_j & (B_i - c) in down(𝒯)}  must lie in I1.
EXACT test (mode 'exact'): own down-sets, encoded with auxiliary variables (see encode_exact).
"""
import sys, json, time, os
from fcommon import *
from pysat.solvers import Cadical153


def bad_sets(items):
    bad = badfn(items)
    m = len(items)
    B1, B2 = {}, {}
    for i, (A, B) in enumerate(items):
        T = A & B
        for s in elems(A & ~T):
            B1[(i, s)] = [j for j in range(m) if j != i and bad((A & ~(1 << s)) & items[j][1])]
        for c in elems(B & ~T):
            B2[(i, c)] = [j for j in range(m) if j != i and bad(items[j][0] & (B & ~(1 << c)))]
    return B1, B2


def solve_full(items, forbid_sides=None):
    """returns (I1 dict i->s, I2 dict i->c) or None."""
    m = len(items)
    B1, B2 = bad_sets(items)
    var = {}
    def v(key):
        if key not in var:
            var[key] = len(var) + 1
        return var[key]
    cls = []
    for i, (A, B) in enumerate(items):
        T = A & B
        sig = v(('sig', i))
        ys = [v(('y', i, s)) for s in elems(A & ~T)]
        zs = [v(('z', i, c)) for c in elems(B & ~T)]
        cls.append([-sig] + ys)
        cls.append([sig] + zs)
        for s in elems(A & ~T):
            y = v(('y', i, s))
            cls.append([-y, sig])
            for j in B1[(i, s)]:
                cls.append([-y, -v(('sig', j))])
        for c in elems(B & ~T):
            z = v(('z', i, c))
            cls.append([-z, -sig])
            for j in B2[(i, c)]:
                cls.append([-z, v(('sig', j))])
    if forbid_sides == 'nontrivial':
        cls.append([v(('sig', i)) for i in range(m)])
        cls.append([-v(('sig', i)) for i in range(m)])
    with Cadical153(bootstrap_with=cls) as S:
        if not S.solve():
            return None
        model = set(l for l in S.get_model() if l > 0)
    I1, I2 = {}, {}
    for i, (A, B) in enumerate(items):
        T = A & B
        if var[('sig', i)] in model:
            I1[i] = next(s for s in elems(A & ~T) if var[('y', i, s)] in model)
        else:
            I2[i] = next(c for c in elems(B & ~T) if var[('z', i, c)] in model)
    return I1, I2


def apply(items, I1, I2):
    F1 = [(items[i][0] & ~(1 << s), items[i][1]) for i, s in sorted(I1.items())]
    F2 = [(items[i][0], items[i][1] & ~(1 << c)) for i, c in sorted(I2.items())]
    return F1, F2


def check_decomp(items, a, b, I1, I2):
    F1, F2 = apply(items, I1, I2)
    ok = True
    for F, aa, bb in ((F1, a - 1, b), (F2, a, b - 1)):
        if F:
            ok &= all(pc(A) == aa and pc(B) == bb and pc(A & B) == 2 for A, B in F)
            ok &= rfam.valid(Fam(F)) if len(F) <= 70 else valid(F)
    return ok


def one(args):
    name, a, b, items = args
    items, a, b = norm_type(items, a, b)
    n = a + b - 2
    X = X_of(items); U = U_of(items)
    t0 = time.time()
    r = solve_full(items)
    rec = dict(name=name, a=a, b=b, m=len(items), X=pc(X), U=pc(U), nonU=pc(X & ~U),
               restricted=pc(X) <= n, splitter=bool(splitters(items)), f=f_bound(a, b))
    if r is None:
        rec["shrinkable"] = False
    else:
        I1, I2 = r
        rec["shrinkable"] = True
        rec["sizes"] = [len(I1), len(I2)]
        rec["checked"] = check_decomp(items, a, b, I1, I2)
    rec["secs"] = round(time.time() - t0, 3)
    return rec


if __name__ == "__main__":
    from multiprocessing import Pool
    out = open(sys.argv[1], "w")
    lim = None
    sets = sys.argv[2:]
    if sets and sets[0].startswith("--limit="):
        lim = int(sets[0].split("=")[1]); sets = sets[1:]
    with Pool(11) as P:
        for s in sets:
            fams = load_any(s, lim)
            t0 = time.time()
            agg = {}
            for rec in P.imap_unordered(one, fams, chunksize=4):
                out.write(json.dumps(rec) + "\n")
                key = (rec["a"] >= 5, rec["restricted"], rec["shrinkable"])
                agg[key] = agg.get(key, 0) + 1
                if rec.get("checked") is False:
                    print("CHECK FAILED", rec["name"], flush=True)
            print(s, {f"a>=5:{k[0]} restr:{k[1]} shrink:{k[2]}": v for k, v in sorted(agg.items())},
                  round(time.time() - t0, 1), "s", flush=True)
