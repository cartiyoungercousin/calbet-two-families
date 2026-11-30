"""End-to-end check of Theorem D (CALBET_I.md section 5) in the referee's field and meet matrix.
For (x, w0) with det M_0(x,w0) != 0 (agent-I GF(2^16)), build the exact cycle-space vector
   h(x,w) = eps [w = w0],  h(x',w) = beta_{Q(w)} + eps [w = partner(w0)],
   h(Q) = beta_Q (+ eps if Q = Q(w0)),  h(P) = eps,
v random of full support, G = h/(v v), and evaluate det of rmat's meet matrix at random eps, beta.
Usage: py e2e_d0.py N [names...]"""
import sys, os, json, random
from icommon import *
from m0single import M0w
sys.path.insert(0, os.path.join(IHERE, "..", "g"))
import e2e
import rgf
from gf import det as gdet


def h_point(s, x, w0, rng):
    pm = partner_map(s); xp = pm[x]; wb = pm[w0]
    eps = rgf.rnd(rng)
    beta = {T: rgf.rnd(rng) for T in s.Ts}
    h = {}
    for w in range(s.N):
        if w in (x, xp):
            continue
        Q = (1 << w) | (1 << pm[w])
        if w == w0:
            h[(x, w)] = eps
        h[(xp, w)] = beta[Q] ^ (eps if w == wb else 0)
    for T in s.Ts:
        u, w = elems(T)
        h[(u, w)] = eps if T == (1 << x) | (1 << xp) else beta[T] ^ (eps if T == (1 << w0) | (1 << wb) else 0)
    # vertex sums zero
    for u in range(s.N):
        t = 0
        for (p, q), val in h.items():
            if u in (p, q):
                t ^= val
        assert t == 0
    return h


def check(s, items, a, b, x, w0, rng):
    h = h_point(s, x, w0, rng)
    v = [rgf.rnd(rng) or 1 for _ in range(s.N)]
    G = {(p, q): rgf.mul(val, rgf.inv(rgf.mul(v[p], v[q]))) for (p, q), val in h.items() if val}
    M = e2e.meet(items, a, b, G, v, s.N)
    return rgf.det(M) != 0


if __name__ == "__main__":
    fams = load_sat(); rng = random.Random(7)
    names = set(sys.argv[2:])
    sel = [f for f in fams if f[0] in names] if names else random.Random(3).sample(fams, int(sys.argv[1]))
    ok = bad = none = 0
    for name, items, a, b in sel:
        s = S(items); pm = partner_map(s); found = None
        for x in range(s.N):
            for w0 in range(s.N):
                if w0 in (x, pm[x]):
                    continue
                if gdet(M0w(s, items, x, pm[x], w0, rng)):
                    found = (x, w0); break
            if found:
                break
        if not found:
            none += 1; print(name, "no (x,w0)"); continue
        r = any(check(s, items, a, b, found[0], found[1], rng) for _ in range(3))
        ok += r; bad += not r
        print(name, a, b, s.m, "x,w0", found, "e2e det!=0", r, flush=True)
    print("ok", ok, "bad", bad, "none", none)
