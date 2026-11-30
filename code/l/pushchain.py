"""Agent L: Lemma L9 (push-out reduction) search + chain to excess 1.

For a point y and an order of X - y, F* replaces y in each set S by the first point of the order
not in S.  If F* is valid with m distinct items, the bound (and det-level Lemma N, by iterated Lemma
L8) for F* gives it for F; F* lives on X - y (excess e-1).  Local search over orders minimises the
number of violated validity conditions; then recurse down to e = 1 and classify with the refereed
results (O1: U != X; Q#: U = X, T not a perfect matching; Hole 1 otherwise).
usage: pushchain.py seconds_per_family out.jsonl files..."""
import sys, json, random, time
from collections import Counter
import numpy as np
from llib import el, bm, pc, valid, Fam


def push_arrays(A, B, y, order):
    yb = np.int64(1) << y
    def s(S):
        out = S.copy()
        has = (S & yb) != 0
        todo = has.copy()
        out[has] &= ~yb
        for t in order:
            tb = np.int64(1) << t
            sel = todo & ((S & tb) == 0)
            out[sel] |= tb
            todo &= ~sel
            if not todo.any():
                break
        return out
    return s(A), s(B)


def violations(A, B):
    T = A & B
    pcT = np.bitwise_count(T)
    v = int((pcT != 2).sum())
    U = np.int64(0)
    for t in T: U |= t
    Tset = np.unique(T[pcT == 2])
    W = A[:, None] & B[None, :]
    pw = np.bitwise_count(W)
    bad = (pw == 0) | ((pw == 1) & ((W & ~U) == 0)) | np.isin(W, Tset)
    np.fill_diagonal(bad, False)
    v += int(bad.sum())
    pairs = set(zip(A.tolist(), B.tolist()))
    v += len(A) - len(pairs)
    return v


def search_y(items, y, X, rng, deadline):
    A = np.array([a for a, b in items], dtype=np.int64); B = np.array([b for a, b in items], dtype=np.int64)
    others = [u for u in X if u != y]
    best = None
    while time.time() < deadline:
        order = others[:]; rng.shuffle(order)
        cur = violations(*push_arrays(A, B, y, order))
        stall = 0
        while cur > 0 and stall < 200 and time.time() < deadline:
            i, j = rng.sample(range(len(order)), 2)
            order[i], order[j] = order[j], order[i]
            v = violations(*push_arrays(A, B, y, order))
            if v <= cur:
                stall = 0 if v < cur else stall + 1
                cur = v
            else:
                order[i], order[j] = order[j], order[i]; stall += 1
        if best is None or cur < best[0]:
            best = (cur, order[:])
        if cur == 0:
            break
    return best


def classify(items):
    f = Fam(items)
    deg = Counter()
    for T in f.Tset:
        for u in el(T): deg[u] += 1
    pm = all(v == 1 for v in deg.values())
    if f.e <= 0: return "R"
    if f.e == 1:
        if f.U != f.Xm: return "O1"
        return "Qsharp" if not pm else "Hole1"
    return None


def chain(items, rng, secs):
    c = classify(items)
    if c: return c, []
    f = Fam(items)
    per = secs / max(1, len(f.X))
    for y in sorted(f.X, key=lambda u: rng.random()):
        best = search_y(items, y, f.X, rng, time.time() + per)
        if best and best[0] == 0:
            A = np.array([a for a, b in items], dtype=np.int64); B = np.array([b for a, b in items], dtype=np.int64)
            As, Bs = push_arrays(A, B, y, best[1])
            new = [(int(a), int(b)) for a, b in zip(As, Bs)]
            assert valid(new) and len(set(new)) == len(new) and Fam(new).N == f.N - 1
            res, path = chain(new, rng, secs / 2)
            return res, [y] + path
    return "stuck_e%d" % f.e, []


if __name__ == "__main__":
    secs = float(sys.argv[1]); out = open(sys.argv[2], "a")
    rng = random.Random(2027)
    for p in sys.argv[3:]:
        agg = Counter()
        import os
        lim = int(os.environ.get("PCLIMIT", "100000"))
        st = int(os.environ.get("PCSTART", "0"))
        for ln, l in enumerate(open(p)):
            if ln < st: continue
            if ln >= st + lim: break
            r = json.loads(l)
            if "items" not in r: continue
            items = [(bm(A), bm(B)) for A, B in r["items"]]
            res, path = chain(items, rng, secs)
            agg[res] += 1
            out.write(json.dumps({"file": p.split("/")[-1], "line": ln, "result": res, "pushed": path}) + "\n"); out.flush()
        print(p.split("/")[-1], dict(agg), flush=True)
