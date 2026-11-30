"""Agent H: Lemma MD_k (multi-part decomposition), exact SAT for k = 2 (and k = 1 = Lemma SD).
Classes for k = 2: 0 -> type (a, b-2) [delete 2 C-points]; 1, 2 -> type (a-1, b-1) [delete one S- and
one C-point]; 3 -> type (a-2, b) [delete 2 S-points].  Each class must be a valid family w.r.t. its OWN
down-set.  Bound: f(a,b-2) + 2 f(a-1,b-1) + f(a-2,b) <= f(a,b) (CALBET_H.md §2).
Every solution is re-checked with the referee's literal validity test."""
import os, sys, json
from itertools import combinations
HH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HH, "..", "f"))
from fcommon import *
from pysat.solvers import Cadical153


def options(A, B, k):
    T = A & B; S = elems(A & ~T); C = elems(B & ~T)
    out = []
    if k == 1:
        out += [(0, 0, bits([c])) for c in C] + [(1, bits([s]), 0) for s in S]
        return out
    out += [(0, 0, bits(cc)) for cc in combinations(C, 2)]
    for cl in (1, 2):
        out += [(cl, bits([s]), bits([c])) for s in S for c in C]
    out += [(3, bits(ss), 0) for ss in combinations(S, 2)]
    return out


def solve(items, k=2):
    m = len(items); Ts = [A & B for A, B in items]
    opts = [options(A, B, k) for A, B in items]
    nc = 2 if k == 1 else 4
    nv = [0]
    def new():
        nv[0] += 1; return nv[0]
    ov = [[new() for _ in o] for o in opts]
    cv = [[new() for _ in range(nc)] for _ in range(m)]
    cls = []
    for i in range(m):
        cls.append(ov[i][:])
        for x in range(len(ov[i])):
            for y in range(x + 1, len(ov[i])):
                cls.append([-ov[i][x], -ov[i][y]])
        for x, (c, ds, dc) in enumerate(opts[i]):
            cls.append([-ov[i][x], cv[i][c]])
        for c in range(nc):   # class var implies some option of that class
            cls.append([-cv[i][c]] + [ov[i][x] for x, o in enumerate(opts[i]) if o[0] == c])
    for i, (Ai, Bi) in enumerate(items):
        for j, (Aj, Bj) in enumerate(items):
            if i == j: continue
            W0 = Ai & Bj
            if pc(W0) > 2 + k: continue
            for x, (c, ds, _) in enumerate(opts[i]):
                for y, (c2, _, dc) in enumerate(opts[j]):
                    if c2 != c: continue
                    W = W0 & ~ds & ~dc
                    base = [-ov[i][x], -ov[j][y]]
                    if W == 0:
                        cls.append(base); continue
                    if pc(W) == 1:
                        ks = [t for t in range(m) if Ts[t] & W]
                    elif pc(W) == 2:
                        ks = [t for t in range(m) if Ts[t] == W]
                    else:
                        continue
                    for t in ks:
                        cls.append(base + [-cv[t][c]])
    with Cadical153(bootstrap_with=cls) as S:
        if not S.solve(): return None
        model = set(l for l in S.get_model() if l > 0)
    parts = {}
    for i in range(m):
        x = next(x for x in range(len(ov[i])) if ov[i][x] in model)
        c, ds, dc = opts[i][x]
        A, B = items[i]
        parts.setdefault(c, []).append((A & ~ds, B & ~dc))
    return parts


def check(parts, a, b, k):
    for c, P in parts.items():
        if not rfam.valid(Fam(P)): return False
        for A, B in P:
            if pc(A & B) != 2: return False
    return True


def bound(a, b, k):
    if k == 1: return f_bound(a - 1, b) + f_bound(a, b - 1)
    return f_bound(a, b - 2) + 2 * f_bound(a - 1, b - 1) + f_bound(a - 2, b)


if __name__ == "__main__":
    import time
    path = sys.argv[1]; k = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    tot = red = 0
    for l in open(path):
        c = json.loads(l)
        it = [(bits(A), bits(B)) for A, B in c["items"]]
        t0 = time.time()
        p = solve(it, k)
        tot += 1
        if p is not None:
            assert check(p, c["a"], c["b"], k); red += 1
        print(c.get("name", "")[-40:], c["a"], c["b"], "m", len(it), "MD%d" % k, p is not None,
              {cl: len(P) for cl, P in (p or {}).items()}, round(time.time() - t0, 2), flush=True)
    print("total", tot, "MD-reducible", red)
