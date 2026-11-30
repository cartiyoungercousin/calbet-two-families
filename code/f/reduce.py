"""Agent F: bound-level reducer.  Every step is a proved reduction (CALBET_F.md §1-§2):
  leaves : m <= 1;  a <= 4 (Theorem 4 / Bollobas / trivial);  restricted (Theorem R);
           |X| = n+1 with U != X (Cor. O1);  U <= Y_i for all i (Theorem U);
  steps  : merge (G1) of non-U points that never share a Y_i (greedy, maximal);
           split at a splitter;  exact shrinking decomposition (Lemma SD);
           exchange moves making a non-U point a splitter (Lemma XS).
Families that admit none of these are 'cores'; they are recorded.
Usage: py reduce.py OUT.jsonl SET [SET ...]"""
import sys, json, time, random
from fcommon import *
from shrinkx import solve_exact
from shrink import apply
from xsplit import potential, sub1, sub2


def cooccur(items, x, y):
    return any(((A | B) >> x) & 1 and ((A | B) >> y) & 1 for A, B in items)


def merge(items, x, y):
    """merge y into x."""
    def mv(S):
        if (S >> y) & 1:
            S = (S & ~(1 << y)) | (1 << x)
        return S
    return [(mv(A), mv(B)) for A, B in items]


def merge_all(items, rng=None):
    while True:
        U = U_of(items); N = elems(X_of(items) & ~U)
        pairs = [(x, y) for i, x in enumerate(N) for y in N[i + 1:] if not cooccur(items, x, y)]
        if not pairs:
            return items
        if rng:
            x, y = rng.choice(pairs)
        else:
            x, y = pairs[0]
        items = merge(items, x, y)


def leaf(items, a, b):
    m = len(items); n = a + b - 2
    if m <= 1: return "m<=1"
    if a <= 4: return "a<=4"
    X = X_of(items); U = U_of(items)
    if pc(X) <= n: return "R"
    if pc(X) == n + 1 and X & ~U: return "O1"
    if all(U & ~(A | B) == 0 for A, B in items): return "U"
    return None


def reduce_(items, a, b, st, depth=0):
    items, a, b = norm_type(items, a, b)
    lf = leaf(items, a, b)
    if lf:
        st["leaves"][lf] = st["leaves"].get(lf, 0) + 1; return
    items = merge_all(items)
    lf = leaf(items, a, b)
    if lf:
        st["leaves"][lf] = st["leaves"].get(lf, 0) + 1; return
    assert valid(items)
    sp = splitters(items)
    if sp:
        st["steps"]["split"] += 1
        x = sp[0]
        reduce_(sub1(items, x), a - 1, b, st, depth + 1); reduce_(sub2(items, x), a, b - 1, st, depth + 1); return
    r = solve_exact(items)
    if r is not None:
        st["steps"]["shrink"] += 1
        F1, F2 = apply(items, *r)
        reduce_(F1, a - 1, b, st, depth + 1); reduce_(F2, a, b - 1, st, depth + 1); return
    r = potential(items, a, b)
    if r is not None:
        st["steps"]["move"] += 1
        x, new = r
        assert valid(new)
        reduce_(sub1(new, x), a - 1, b, st, depth + 1); reduce_(sub2(new, x), a, b - 1, st, depth + 1); return
    X = X_of(items); U = U_of(items)
    st["cores"].append(dict(a=a, b=b, m=len(items), excess=pc(X) - (a + b - 2), U=pc(U), nonU=pc(X & ~U),
                            f=f_bound(a, b), items=[[elems(A), elems(B)] for A, B in items]))


def one(args):
    name, a, b, items = args
    st = dict(leaves={}, steps=dict(split=0, shrink=0, move=0), cores=[])
    reduce_(items, a, b, st)
    return dict(name=name, a=min(a, b), b=max(a, b), m=len(items), **st)


if __name__ == "__main__":
    from multiprocessing import Pool
    out = open(sys.argv[1], "w")
    sets = sys.argv[2:]; lim = None
    if sets and sets[0].startswith("--limit="):
        lim = int(sets[0].split("=")[1]); sets = sets[1:]
    with Pool(11) as P:
        for s in sets:
            t0 = time.time(); tot = a5 = clo = 0; coreinfo = {}
            for rec in P.imap_unordered(one, load_any(s, lim), chunksize=2):
                out.write(json.dumps(rec) + "\n")
                tot += 1
                if rec["a"] >= 5:
                    a5 += 1; clo += not rec["cores"]
                for c in rec["cores"]:
                    k = (c["a"], c["b"], c["excess"], "U=X" if c["nonU"] == 0 else f"nonU={c['nonU']}")
                    coreinfo[k] = coreinfo.get(k, 0) + 1
            print(s, dict(families=tot, a_ge5=a5, a_ge5_fully_reduced=clo), round(time.time() - t0, 1), "s", flush=True)
            print("   cores (a,b,|X|-n,nonU):", dict(sorted(coreinfo.items())), flush=True)
