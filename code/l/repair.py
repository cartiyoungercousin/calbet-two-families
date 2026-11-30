"""Agent L round 3: Lemma L11 (one-sided push-out with free completion).

m <= f needs only the A-side c-vectors iota_F phi(A_i) to be independent (Remark W).  Under the
push-out flag of Lemma L9 their leading terms are the c-vectors of the pushed sets A*_i, so it is
enough to find ANY b-sets B'_i (on X - y) with {(A*_i, B'_i)} a valid family of m distinct items
(then Lemma N / the bound for it applies; symmetrically with the roles of A and B exchanged).
Search: best push-out orders (pushchain.search_y), then greedy repair of the free side by
single-point swaps minimising the violation count; recurse to e = 1 and classify (O1 / Q# /
Hole 1).  Every final family is re-checked literally (llib.valid).
usage: repair.py secs out.jsonl part nparts file"""
import sys, json, random, time
from collections import Counter
import numpy as np
from llib import el, bm, pc, valid, Fam
from pushchain import push_arrays, search_y, violations, classify


def repair_side(Afix, Bfree, Xp, rng, deadline, b):
    """greedy: modify Bfree (numpy) by swaps inside Xp to reach 0 violations."""
    Xl = el(Xp)
    cur = violations(Afix, Bfree)
    stall = 0
    while cur > 0 and time.time() < deadline and stall < 400:
        i = rng.randrange(len(Bfree))
        B = int(Bfree[i])
        out_pts = el(B); in_pts = [u for u in Xl if not (B >> u) & 1]
        u = rng.choice(out_pts); w = rng.choice(in_pts)
        nb = (B & ~(1 << u)) | (1 << w)
        old = Bfree[i]; Bfree[i] = nb
        v = violations(Afix, Bfree)
        if v <= cur:
            stall = 0 if v < cur else stall + 1
            cur = v
        else:
            Bfree[i] = old; stall += 1
    return cur


def one_step(items, rng, secs):
    f = Fam(items)
    A = np.array([a for a, b in items], dtype=np.int64); B = np.array([b for a, b in items], dtype=np.int64)
    t_end = time.time() + secs
    ys = sorted(f.X, key=lambda u: rng.random())
    for y in ys:
        if time.time() > t_end: break
        best = search_y(items, y, f.X, rng, time.time() + secs / (2 * len(f.X)))
        if best is None: continue
        As, Bs = push_arrays(A, B, y, best[1])
        Xp = f.Xm & ~(1 << y)
        for side in (0, 1):     # 0: keep A* (pushed), repair B;  1: keep B*, repair A (transpose)
            if side == 0:
                fix, free = As.copy(), Bs.copy()
                if len(set(fix.tolist())) < len(fix): continue    # A* must be distinct for c-vectors
                v = repair_side(fix, free, Xp, rng, time.time() + secs / (2 * len(f.X)), f.b)
                cand = [(int(a), int(b2)) for a, b2 in zip(fix, free)]
            else:
                fix, free = Bs.copy(), As.copy()
                if len(set(fix.tolist())) < len(fix): continue
                v = repair_side(free * 0 + fix, free, Xp, rng, 0, f.a)   # placeholder, replaced below
                # repair A with B fixed: violations(A, B) is not symmetric, so swap roles explicitly
                Bf = fix; Af = free
                cur = violations(Af, Bf); stall = 0; dl = time.time() + secs / (2 * len(f.X))
                Xl = el(Xp)
                while cur > 0 and time.time() < dl and stall < 400:
                    i = rng.randrange(len(Af)); S = int(Af[i])
                    u = rng.choice(el(S)); w = rng.choice([q for q in Xl if not (S >> q) & 1])
                    old = Af[i]; Af[i] = (S & ~(1 << u)) | (1 << w)
                    vv = violations(Af, Bf)
                    if vv <= cur:
                        stall = 0 if vv < cur else stall + 1; cur = vv
                    else:
                        Af[i] = old; stall += 1
                v = cur
                cand = [(int(a), int(b2)) for a, b2 in zip(Af, Bf)]
            if v == 0 and valid(cand) and len(set(cand)) == len(cand) and Fam(cand).N <= f.N - 1:
                return cand, (y, side)
    return None, None


def chain(items, rng, secs, depth=0):
    c = classify(items)
    if c: return c, []
    new, how = one_step(items, rng, secs)
    if new is None:
        return "stuck_e%d" % Fam(items).e, []
    res, path = chain(new, rng, secs, depth + 1)
    return res, [how] + path


if __name__ == "__main__":
    secs = float(sys.argv[1]); out = open(sys.argv[2], "a")
    part, nparts = int(sys.argv[3]), int(sys.argv[4]); path = sys.argv[5]
    only = None
    if len(sys.argv) > 6:
        only = set(int(t) for t in open(sys.argv[6]).read().split())
    rng = random.Random(1000 + part)
    for ln, l in enumerate(open(path)):
        if ln % nparts != part: continue
        if only is not None and ln not in only: continue
        r = json.loads(l)
        items = [(bm(A), bm(B)) for A, B in r["items"]]
        res, pth = chain(items, rng, secs)
        out.write(json.dumps({"file": path.split("/")[-1], "line": ln, "result": res, "steps": pth}) + "\n"); out.flush()
