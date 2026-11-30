"""Which canonical ORDER rules suffice?  For each family and rule, try Proposition E with that fixed
order only (A-side; ghosts: none / forced singletons / all non-U; every even d; 6 random generic
sequential placements each), with the independent end-to-end check (propE.cverify).
Rules: heur (agent D's min-feedback greedy, no noise), Tlex (by T-pair, ties by index),
UAsc/UDesc (by |A_i & U|), SUasc (by |S_i & U|), CUdesc (by |C_i & U| desc), rev_heur.
Usage: py ordertest.py out.jsonl SET [SET ..] [--limit L]"""
import sys, json, random
from multiprocessing import Pool
from ecommon import *
import propE, tri


def rules(items, U):
    m = len(items); rng = random.Random(0)
    h = tri.heuristic_order(items, U, rng, noise=0)
    T = [A & B for A, B in items]
    return {
        "heur": h, "rev_heur": h[::-1],
        "Tlex": sorted(range(m), key=lambda i: (T[i], i)),
        "UAsc": sorted(range(m), key=lambda i: (pc(items[i][0] & U), i)),
        "UDesc": sorted(range(m), key=lambda i: (-pc(items[i][0] & U), i)),
        "SUasc": sorted(range(m), key=lambda i: (pc(items[i][0] & ~items[i][1] & U), i)),
        "CUdesc": sorted(range(m), key=lambda i: (-pc(items[i][1] & ~items[i][0] & U), i)),
    }


def try_order(items, a, b, order, rng, places=6):
    n = a + b - 2; F, X, U, Ts = info(items); Xl = elems(X); nonU = [x for x in Xl if not (U >> x) & 1]
    Z, singles = propE.zero_pairs(items, order, lambda i, j: "A")
    if any(Q in Z for Q in Ts): return None
    forced = set(y for y in singles if not (U >> y) & 1)
    for ghosts in (set(), forced, set(nonU)):
        for d in range(n - n % 2, 1, -2):
            for _ in range(places):
                porder = list(Xl); rng.shuffle(porder)
                phib = propE.place(items, U, Z, ghosts, d, rng, porder)
                if phib is None: continue
                st = propE.bsharp_ok(items, phib, d, a)
                if any(s is None for s in st): continue
                trio, nz = propE.cverify(items, a, b, order, phib, d, rng)
                if trio and nz: return d
    return None


def job(f):
    name, a, b, items = f; F, X, U, Ts = info(items); rng = random.Random(1)
    out = dict(name=name, a=a, b=b, m=len(items), X=pc(X), U=pc(U))
    for k, o in rules(items, U).items():
        out[k] = try_order(items, a, b, o, rng)
    return out


if __name__ == "__main__":
    args = sys.argv[1:]; limit = None
    if "--limit" in args:
        k = args.index("--limit"); limit = int(args[k + 1]); del args[k:k + 2]
    out = args[0]; fams = []
    for s in args[1:]:
        fams += [f for f in load(s, limit) if pc(info(f[3])[1]) > f[1] + f[2] - 2 and len(f[3]) <= 80]
    with Pool(11) as P, open(out, "w") as fo:
        for r in P.imap_unordered(job, fams, chunksize=2):
            fo.write(json.dumps(r) + "\n"); fo.flush()
    R = [json.loads(l) for l in open(out)]
    keys = [k for k in R[0] if k not in ("name", "a", "b", "m", "X", "U")]
    print(json.dumps(dict(families=len(R), **{k: sum(r[k] is not None for r in R) for k in keys},
                          any=sum(any(r[k] is not None for k in keys) for r in R))))
