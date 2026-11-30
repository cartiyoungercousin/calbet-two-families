"""Explicit Theorem E-PM certificate and end-to-end check (agent E).
Given a PM family and a good mu (disjoint from T, acyclic mu-labelled arcs):
 G = Tutte matrix of T u mu, random nonzero weights, one mu-weight per alternating cycle rescaled so
 that prod_T = prod_mu on that cycle; phibar = symplectic factor of G (referee rmat.symplectic_psi);
 order = a topological order of the mu-labelled arcs, so every such arc is forward.
End-to-end check with agent D's tri.end_to_end (referee meet matrix): M_ij = 0 for j < i, det M != 0.
Usage: py pm_construct.py SET [limit]"""
import sys, json, random
from ecommon import *
import pm_mu, tri, rgf, rmat
mul = rgf.mul


def topo(m, arcs):
    indeg = [0] * m; adj = [[] for _ in range(m)]
    for i, j in arcs: adj[i].append(j); indeg[j] += 1
    st = [i for i in range(m) if indeg[i] == 0]; out = []
    while st:
        u = st.pop(); out.append(u)
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0: st.append(v)
    return out


def certificate(items, a, b, mu, rng):
    F, X, U, Ts = info(items); m = len(items); pts = elems(X); idx = {x: k for k, x in enumerate(pts)}; N = len(pts)
    w = {e: (rgf.rnd(rng) or 1) for e in list(Ts) + list(mu)}
    # alternating cycles of T u mu
    Tp = {}; Mp = {}
    for e in Ts: p, q = elems(e); Tp[p] = q; Tp[q] = p
    for e in mu: p, q = elems(e); Mp[p] = q; Mp[q] = p
    seen = set()
    for x0 in pts:
        if x0 in seen: continue
        cyc_T, cyc_M = [], []; x = x0
        while True:
            seen.add(x); y = Tp[x]; seen.add(y); cyc_T.append((1 << x) | (1 << y))
            z = Mp[y]; cyc_M.append((1 << y) | (1 << z)); x = z
            if x == x0: break
        pT = 1
        for e in cyc_T: pT = mul(pT, w[e])
        pM = 1
        for e in cyc_M[1:]: pM = mul(pM, w[e])
        w[cyc_M[0]] = mul(pT, rgf.inv(pM))      # balance: prod_T = prod_mu
    G = [[0] * N for _ in range(N)]
    for e, c in w.items():
        p, q = elems(e); G[idx[p]][idx[q]] = G[idx[q]][idx[p]] = c
    Psi, s = rmat.symplectic_psi(G, N); d = 2 * s
    assert d <= a + b - 2, (d, a + b - 2)
    phib = {x: [Psi[r][idx[x]] for r in range(d)] for x in pts}
    lab = {}
    for i, (A, _) in enumerate(items):
        for j, (_, B) in enumerate(items):
            if i != j and pc(A & B) == 2: lab.setdefault(A & B, []).append((i, j))
    arcs = [ij for e in mu for ij in lab.get(e, [])]
    order = topo(m, arcs); assert len(order) == m
    trio, nz, diag = tri.end_to_end(items, a, b, order, phib, d, rng)
    return dict(d=d, tri=trio, det=nz, mu_arcs=len(arcs))


if __name__ == "__main__":
    which = sys.argv[1]; limit = int(sys.argv[2]) if len(sys.argv) > 2 else None
    tot = ok = 0; rng = random.Random(3)
    for name, a, b, items in load(which, limit):
        F, X, U, Ts = info(items)
        if not (pc(X) == a + b - 1 and U == X): continue
        g, t, mu = pm_mu.count(items, stop_at=1)
        tot += 1
        if mu is None: print("NO GOOD MU", name); continue
        r = certificate(items, a, b, mu, rng)
        ok += r["tri"] and r["det"]
        if not (r["tri"] and r["det"]): print("FAIL", name, r)
    print(json.dumps(dict(set=which, families=tot, certified=ok)))
