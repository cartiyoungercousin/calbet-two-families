"""Agent F: EXACT shrinking decompositions (own down-sets of F1 and F2), SAT-encoded.
side var sig_i (true = I1).  For i in I1 deleting s from A_i and j in I1 (j != i), W = (A_i - s) & B_j
must avoid down(𝒯_1): W != 0; if W = {u} then every k with u in T_k is in I2; if W is a pair P then
every k with T_k = P is in I2 (all as clauses).  Symmetrically for I2 with W = A_j & (B_i - c)."""
import sys, json, time
from fcommon import *
from pysat.solvers import Cadical153
from shrink import apply, check_decomp


def encode(items, extra=None):
    m = len(items)
    Ts = [A & B for A, B in items]
    var = {}
    def v(key):
        if key not in var:
            var[key] = len(var) + 1
        return var[key]
    cls = []
    def forbid(lits, W, same_side_positive):
        # lits: conjunction (as list of literals) implying W must not be in down(T_side)
        # same_side_positive: literal meaning "k is on this side" for k -> function
        if W == 0:
            cls.append([-l for l in lits]); return
        if W & (W - 1) == 0:
            ks = [k for k in range(m) if Ts[k] & W]
        elif pc(W) == 2:
            ks = [k for k in range(m) if Ts[k] == W]
        else:
            return
        for k in ks:
            cls.append([-l for l in lits] + [-same_side_positive(k)])
    for i, (A, B) in enumerate(items):
        T = Ts[i]
        sig = v(('sig', i))
        cls.append([-sig] + [v(('y', i, s)) for s in elems(A & ~T)])
        cls.append([sig] + [v(('z', i, c)) for c in elems(B & ~T)])
        for s in elems(A & ~T):
            y = v(('y', i, s)); cls.append([-y, sig])
            for j in range(m):
                if j == i: continue
                W = (A & ~(1 << s)) & items[j][1]
                forbid([y, v(('sig', j))], W, lambda k: v(('sig', k)))
        for c in elems(B & ~T):
            z = v(('z', i, c)); cls.append([-z, -sig])
            for j in range(m):
                if j == i: continue
                W = items[j][0] & (B & ~(1 << c))
                forbid([z, -v(('sig', j))], W, lambda k: -v(('sig', k)))
    return var, cls


def solve_exact(items):
    var, cls = encode(items)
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


def one(args):
    name, a, b, items = args
    items, a, b = norm_type(items, a, b)
    n = a + b - 2
    X = X_of(items); U = U_of(items)
    r = solve_exact(items)
    rec = dict(name=name, a=a, b=b, m=len(items), X=pc(X), U=pc(U), nonU=pc(X & ~U),
               restricted=pc(X) <= n, f=f_bound(a, b), shrinkable=r is not None)
    if r is not None:
        rec["sizes"] = [len(r[0]), len(r[1])]
        rec["checked"] = check_decomp(items, a, b, *r)
    return rec


if __name__ == "__main__":
    from multiprocessing import Pool
    out = open(sys.argv[1], "w")
    sets = sys.argv[2:]; lim = None
    if sets and sets[0].startswith("--limit="):
        lim = int(sets[0].split("=")[1]); sets = sets[1:]
    with Pool(11) as P:
        for s in sets:
            agg = {}; t0 = time.time()
            for rec in P.imap_unordered(one, load_any(s, lim), chunksize=4):
                out.write(json.dumps(rec) + "\n")
                key = (rec["a"] >= 5, rec["restricted"], rec["shrinkable"])
                agg[key] = agg.get(key, 0) + 1
                if rec.get("checked") is False:
                    print("CHECK FAILED", rec["name"], flush=True)
            print(s, {f"a>=5:{k[0]} restr:{k[1]} shrink:{k[2]}": v for k, v in sorted(agg.items())},
                  round(time.time() - t0, 1), "s", flush=True)
