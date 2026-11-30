"""End-to-end checks with the REFEREE's field (rgf) and meet matrix (rmat.Ctx), independent of
gcommon's GF(2^16) and of the formula M_ij = G(W_ij) v(r_ij).

From an alternating G with G v = 0 (v_u0 != 0): phi(e_u) = e_u (u != u0, coordinates X - u0),
phi(e_u0) = sum_{u != u0} (v_u / v_u0) e_u, so ker phi = <v>; F(e_u, e_w) = G(u, w) on X - u0.
Then F(phi u, phi w) = G(u, w) for all u, w (uses G v = 0).
  qsharp : pivot x (non-cut vertex of a T-component of size >= 3), G_K generic on T - x,
           p generic, G(x, .) = G_K p.  Check: every nonzero off-diagonal entry is an arc with
           x in A_i & B_j, and det M != 0.
  cyc    : PM families, E from logs/cyccrit_pm.jsonl (+ pairs labelling no arc), h generic in the
           cycle space of T + E, g = h/(v v).  Check: M triangular in a topological order of the
           nonzero arcs, det M != 0.
Usage: py e2e.py qsharp|cyc N_per_set sets..."""
import sys, json, random
from itertools import combinations
import networkx as nx
from gcommon import load_set, S, elems, bits, pc
import rmat, rgf
from rfam import Fam

mul, inv, rnd = rgf.mul, rgf.inv, rgf.rnd


def meet(items, a, b, G, v, N):
    u0 = next(u for u in range(N) if v[u])
    cols = [u for u in range(N) if u != u0]; n = len(cols); idx = {u: k for k, u in enumerate(cols)}
    phi = {}
    for u in cols:
        e = [0] * n; e[idx[u]] = 1; phi[u] = e
    e = [0] * n
    for u in cols:
        e[idx[u]] = mul(v[u], inv(v[u0]))
    phi[u0] = e
    F = {}
    for p, q in combinations(cols, 2):
        g = G.get((p, q), 0) or G.get((q, p), 0)
        if g:
            F[(idx[p], idx[q])] = g
    # consistency F(phi u, phi w) == G(u,w)
    for p, q in combinations(range(N), 2):
        assert rmat.Fval(F, phi[p], phi[q]) == (G.get((p, q), 0) or G.get((q, p), 0))
    return rmat.Ctx(Fam(items), a, b, phi).M(F)


def Gdict_apply(G, v, N):
    out = [0] * N
    for (p, q), g in G.items():
        out[p] ^= mul(g, v[q]); out[q] ^= mul(g, v[p])
    return out


def qsharp_point(s, rng):
    H = nx.Graph(); H.add_nodes_from(range(s.N))
    for T in s.Ts:
        H.add_edge(*elems(T))
    cut = set(nx.articulation_points(H))
    x = next(u for u in range(s.N) if len(nx.node_connected_component(H, u)) >= 3 and u not in cut)
    G = {}
    for T in s.Ts:
        p, q = elems(T)
        if x not in (p, q):
            G[(p, q)] = rnd(rng)
    v = [rnd(rng) for _ in range(s.N)]; v[x] = 1
    q = Gdict_apply(G, v, s.N)        # G_K p (x has no G_K edges yet)
    q[x] = 0
    for u in range(s.N):
        if u != x and q[u]:
            G[(min(x, u), max(x, u))] = q[u]
    assert not any(Gdict_apply(G, v, s.N))
    return G, v, x


def cyc_point(s, Elab, rng):
    E = set(bits(e) for e in Elab)
    for p, q in combinations(range(s.N), 2):
        e = (1 << p) | (1 << q)
        if e not in s.Ts and e not in s.lab:
            E.add(e)
    Hg = nx.Graph(); Hg.add_nodes_from(range(s.N))
    for e in list(s.Ts) + list(E):
        Hg.add_edge(*elems(e))
    h = {}
    for cyc in nx.cycle_basis(Hg):
        c = rnd(rng)
        for k in range(len(cyc)):
            p, q = sorted((cyc[k], cyc[(k + 1) % len(cyc)]))
            h[(p, q)] = h.get((p, q), 0) ^ c
    v = [rnd(rng) for _ in range(s.N)]
    G = {(p, q): mul(val, inv(mul(v[p], v[q]))) for (p, q), val in h.items() if val}
    assert not any(Gdict_apply(G, v, s.N))
    return G, v


def run_qsharp(items, a, b, rng):
    s = S(items)
    G, v, x = qsharp_point(s, rng)
    M = meet(items, a, b, G, v, s.N)
    supp = all(((items[i][0] >> x) & 1 and (items[j][1] >> x) & 1) for i in range(s.m) for j in range(s.m)
               if i != j and M[i][j])
    return supp and rgf.det(M) != 0


def run_cyc(items, a, b, Elab, rng):
    s = S(items)
    G, v = cyc_point(s, Elab, rng)
    M = meet(items, a, b, G, v, s.N)
    import gcommon
    nz = [(i, j) for i in range(s.m) for j in range(s.m) if i != j and M[i][j]]
    return gcommon.topo(s.m, nz) is not None and all(M[i][i] for i in range(s.m)) and rgf.det(M) != 0


if __name__ == "__main__":
    mode, per = sys.argv[1], int(sys.argv[2]); rng = random.Random(99)
    tot = {}
    if mode == "qsharp":
        for which in sys.argv[3:]:
            fams = [f for f in load_set(which) if len(S(f[1]).Ts) * 2 != S(f[1]).N]
            rng.shuffle(fams); ok = 0; k = 0
            for name, items, a, b in fams[:per]:
                k += 1; good = any(run_qsharp(items, a, b, rng) for _ in range(3)); ok += good
                if not good:
                    print("FAIL", name)
            tot[which] = f"{ok}/{k}"
    else:
        cert = {}
        for l in open("logs/cyccrit_pm.jsonl"):
            r = json.loads(l)
            if r["status"] == "OK":
                cert[r["name"]] = r["E_lab"]
        for which in sys.argv[3:]:
            fams = [f for f in load_set(which) if f[0] in cert]
            rng.shuffle(fams); ok = 0; k = 0
            for name, items, a, b in fams[:per]:
                k += 1; good = any(run_cyc(items, a, b, cert[name], rng) for _ in range(3)); ok += good
                if not good:
                    print("FAIL", name)
            tot[which] = f"{ok}/{k}"
    print(mode, json.dumps(tot))
