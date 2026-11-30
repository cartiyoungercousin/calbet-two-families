"""End-to-end check of Theorem D' (full a') in the referee's field/meet matrix (rgf, rmat via
g/e2e.meet).  Exact cycle-space vector: h(x,w) = eps a'_w, h(x',w) = beta_{Q(w)} + eps a'_{wbar},
h(Q) = beta_Q + eps (a'_w + a'_wbar), h(P) = eps sum a'.  v random full support, G = h/(v v).
Usage: py e2e_full.py N [names...]   (N random saturated families, or the named ones)"""
import sys, os, random
from icommon import *
sys.path.insert(0, os.path.join(IHERE, "..", "g"))
import e2e, rgf


def h_full(s, x, rng):
    pm = partner_map(s); xp = pm[x]
    eps = rgf.rnd(rng); ap = {w: rgf.rnd(rng) for w in range(s.N) if w not in (x, xp)}
    beta = {T: rgf.rnd(rng) for T in s.Ts}
    h = {}; sig = 0
    for w, val in ap.items():
        h[(x, w)] = rgf.mul(eps, val); sig ^= val
        h[(xp, w)] = beta[(1 << w) | (1 << pm[w])] ^ rgf.mul(eps, ap[pm[w]])
    for T in s.Ts:
        u, w = elems(T)
        h[(u, w)] = rgf.mul(eps, sig) if x in (u, w) else beta[T] ^ rgf.mul(eps, ap[u] ^ ap[w])
    for u in range(s.N):
        t = 0
        for (p, q), val in h.items():
            if u in (p, q):
                t ^= val
        assert t == 0, "not in cycle space"
    return h


def check(s, items, a, b, x, rng):
    h = h_full(s, x, rng)
    v = [rgf.rnd(rng) or 1 for _ in range(s.N)]
    G = {(p, q): rgf.mul(val, rgf.inv(rgf.mul(v[p], v[q]))) for (p, q), val in h.items() if val}
    return rgf.det(e2e.meet(items, a, b, G, v, s.N)) != 0


if __name__ == "__main__":
    fams = load_sat(); rng = random.Random(9)
    names = set(sys.argv[2:])
    sel = [f for f in fams if f[0] in names] if names else random.Random(4).sample(fams, int(sys.argv[1]))
    ok = 0
    for name, items, a, b in sel:
        s = S(items); x = rng.randrange(s.N)
        r = any(check(s, items, a, b, x, rng) for _ in range(3))
        ok += r
        print(name, a, b, s.m, "x", x, "e2e det != 0:", r, flush=True)
    print("ok", ok, "of", len(sel))
