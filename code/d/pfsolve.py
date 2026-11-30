"""Pfaffian-completion solver for Prop. 4 on families with |X| = n+1 (all points live).
For an order: Z = labels of backward arcs (all Q with W <= Q <= A_i); S = all other pairs.
G = generic alternating matrix supported on S; if |X| is even, make Pf G = 0 by solving the
(multilinear) Pfaffian for one entry e in S minus calT:  G_e = Pf(G|G_e=0) / Pf(G minus rows/cols of e),
using Pf = sqrt(det) (char 2, Frobenius is bijective).  Then rank G <= n; phibar = symplectic
factor of G (referee's symplectic_psi), omega standard; check (a), (b) and run the end-to-end
meet-matrix test of tri.py."""
import sys, json, random, time
from common import *
import rmat, tri

def gf_sqrt(a):
    if a == 0:
        return 0
    return rgf.EXP[(rgf.LOG[a] * 32768) % 65535]


def pf(Mx):
    return gf_sqrt(rgf.det(Mx)) if Mx else 1


def try_order(items, a, b, order, rng):
    n = a + b - 2; fam = Fam(items); Xl = elems(fam.X()); N = len(Xl)
    idx = {x: t for t, x in enumerate(Xl)}
    Z, _ = tri.zero_pairs(items, order)
    Ts = fam.Tset()
    if any(Q in Z for Q in Ts):
        return None
    G = [[0] * N for _ in range(N)]
    S = []
    for u in range(N):
        for v in range(u + 1, N):
            if bits((Xl[u], Xl[v])) not in Z:
                w = rgf.rnd(rng); G[u][v] = G[v][u] = w; S.append((u, v))
    if N > n:
        if N != n + 1:
            return None
        if N % 2 == 0:
            cand = [e for e in S if bits((Xl[e[0]], Xl[e[1]])) not in Ts]
            rng.shuffle(cand)
            done = False
            for (u, v) in cand[:12]:
                G[u][v] = G[v][u] = 0
                p0 = pf(G)
                sub = [[G[r][c] for c in range(N) if c not in (u, v)] for r in range(N) if r not in (u, v)]
                ps = pf(sub)
                if ps:
                    w = rgf.mul(p0, rgf.inv(ps))
                    if w:
                        G[u][v] = G[v][u] = w
                        done = True; break
                G[u][v] = G[v][u] = rgf.rnd(rng)
            if not done:
                return None
            assert rgf.det(G) == 0
    Psi, s = rmat.symplectic_psi(G, N)
    d = 2 * s
    if d > n or d == 0:
        return None
    phib = {Xl[c]: [Psi[r][c] for r in range(d)] for c in range(N)}
    for T in Ts:
        p, q = elems(T)
        if not tri.omega(phib[p], phib[q]):
            return None
    for A, B in items:
        if rgf.rank([phib[y] for y in elems(A | B)]) < d:
            return None
    t_ok, nz, diag = tri.end_to_end(items, a, b, order, phib, d, rng)
    return dict(ok=bool(t_ok and nz), end_to_end_tri=t_ok, end_to_end_det=nz, diagonal=diag, d=d, order=order)


def solve(items, a, b, rng, budget_s):
    t0 = time.time(); U = Fam(items).U(); k = 0
    while time.time() - t0 < budget_s:
        k += 1
        if k % 2:
            order = tri.heuristic_order(items, U, rng, noise=rng.choice([0, 0.5, 2, 5, 20]))
        else:
            order = list(range(len(items))); rng.shuffle(order)
        r = try_order(items, a, b, order, rng)
        if r is not None:
            r.update(orders_tried=k, sec=round(time.time() - t0, 2))
            return r
    return dict(ok=False, orders_tried=k, sec=round(time.time() - t0, 2))


if __name__ == "__main__":
    d = json.load(open(sys.argv[1])); budget = float(sys.argv[2])
    for t, r in enumerate(d["families"]):
        items = [(bits(A), bits(B)) for A, B in r["family"]]
        res = solve(items, r["a"], r["b"], random.Random(t), budget)
        res.pop("order", None)
        print(json.dumps(dict(idx=t, a=r["a"], b=r["b"], m=len(items), **res)), flush=True)
