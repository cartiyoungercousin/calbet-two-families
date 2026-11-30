"""Agent M (round 6): independent walk-formula construction of the Schur pencil S(a') = sum_w a'_w N_w.

Conventions (CALBET_BARRIER_V3 §4.2, CALBET_K §2.1).  Orientation x of the T-pair P = {x, x'}.
Classes: Pi (T = P), al (x in S, x' in C), be (x in C, x' in S).  Arcs with label {x,u} carry a'_u,
arcs with label {x',u} carry beta_{Q(u)} (beta -> alpha arcs dropped).  Schur complement on Pi:

  S = sigma I + Xa Y_aPi + Y_Pib Xb + Xa Y_ab Xb,
  Xa[i][k] = beta_{Q(u)}/beta_{T_k}   (Pi_i -x'-> al_k, label {x',u})
  Xb[l][j] = beta_{Q(v)}/beta_{T_l}   (be_l -x'-> Pi_j, label {x',v})
  Y_*      = x-arc matrices (entry = label u, carries a'_u).

So N_w = I + (walk sums whose x-arc has label {x,w}).  This file does NOT use the elimination-based
Schur code of compute/calbet/k (schurdiag.py); it builds N_w from walks directly.  Arithmetic GF(2^16)
from referee4/r4lib.py (char 2 is essential).
"""
import os, sys, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import mul, inv, rnd, det, rank, nullspace  # noqa: E402

fz = frozenset
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "k", "data")


def load_all():
    """(name, items, pmap) for every stored family in compute/calbet/k/data."""
    out = []
    for fn in sorted(os.listdir(DATA)):
        if not fn.endswith(".jsonl"):
            continue
        for ln, line in enumerate(open(os.path.join(DATA, fn))):
            d = json.loads(line)
            items = [(fz(A), fz(B)) for A, B in d["family"]]
            N = max(max(A | B) for A, B in items) + 1
            if d.get("std_pm"):
                pmap = {u: u ^ 1 for u in range(N)}
            else:
                pmap = {}
                for A, B in items:
                    u, w = sorted(A & B); pmap[u] = w; pmap[w] = u
                if len(pmap) < N:   # not every pair present as a T: fall back to the standard PM
                    for u in range(N):
                        pmap.setdefault(u, u ^ 1)
            out.append((f"{fn}#{ln}:{d.get('name','')}", items, pmap))
    return out


def classes(items, x, pmap):
    xp = pmap[x]; P = fz((x, xp))
    Pi, al, be = [], [], []
    for i, (A, B) in enumerate(items):
        if A & B == P: Pi.append(i)
        elif x in A - B and xp in B - A: al.append(i)
        elif x in B - A and xp in A - B: be.append(i)
    return Pi, al, be


def lab(items, i, j, z):
    """the other point of the label A_i ∩ B_j if it is {z, u}; else None"""
    W = items[i][0] & items[j][1]
    if len(W) == 2 and z in W:
        (u,) = W - {z}
        return u
    return None


def pencil(items, x, pmap, beta):
    """returns (Pi, K, Ns) with Ns[w] a t x t matrix over GF(2^16) (dict w -> matrix)."""
    xp = pmap[x]
    Pi, al, be = classes(items, x, pmap)
    N = len(pmap)
    K = [w for w in range(N) if w not in (x, xp)]
    Q = lambda u: fz((u, pmap[u]))
    T = lambda i: items[i][0] & items[i][1]
    t = len(Pi)
    Ns = {w: [[int(i == j) for j in range(t)] for i in range(t)] for w in K}
    Xa = [[0] * len(al) for _ in Pi]
    for a_, i in enumerate(Pi):
        for k_, k in enumerate(al):
            u = lab(items, i, k, xp)
            if u is not None:
                Xa[a_][k_] = mul(beta[Q(u)], inv(beta[T(k)]))
    Xb = [[0] * t for _ in be]
    for l_, l in enumerate(be):
        for b_, j in enumerate(Pi):
            v = lab(items, l, j, xp)
            if v is not None:
                Xb[l_][b_] = mul(beta[Q(v)], inv(beta[T(l)]))
    # al -> Pi x-arcs
    for k_, k in enumerate(al):
        for b_, j in enumerate(Pi):
            w = lab(items, k, j, x)
            if w is None: continue
            M = Ns[w]
            for a_ in range(t):
                if Xa[a_][k_]: M[a_][b_] ^= Xa[a_][k_]
    # Pi -> be x-arcs
    for a_, i in enumerate(Pi):
        for l_, l in enumerate(be):
            w = lab(items, i, l, x)
            if w is None: continue
            M = Ns[w]
            for b_ in range(t):
                if Xb[l_][b_]: M[a_][b_] ^= Xb[l_][b_]
    # al -> be x-arcs
    for k_, k in enumerate(al):
        for l_, l in enumerate(be):
            w = lab(items, k, l, x)
            if w is None: continue
            M = Ns[w]
            for a_ in range(t):
                if not Xa[a_][k_]: continue
                for b_ in range(t):
                    if Xb[l_][b_]: M[a_][b_] ^= mul(Xa[a_][k_], Xb[l_][b_])
    return Pi, K, Ns


def combo(Ns, K, ap):
    t = len(next(iter(Ns.values())))
    S = [[0] * t for _ in range(t)]
    for w in K:
        c = ap[w]
        for i in range(t):
            Ri, Si = Ns[w][i], S[i]
            for j in range(t):
                if Ri[j]: Si[j] ^= mul(c, Ri[j])
    return S


def rand_beta(pmap, rng):
    return {fz((u, pmap[u])): rnd(rng) for u in pmap}


def fails(items, x, pmap, rng, tries=2):
    """generic det S == 0 (tested at `tries` random (a', beta))"""
    for _ in range(tries):
        Pi, K, Ns = pencil(items, x, pmap, rand_beta(pmap, rng))
        if not Pi: return False
        if det(combo(Ns, K, {w: rnd(rng) for w in K})): return False
    return True


def support(Ns_list, t):
    """support digraph of S over several beta draws: arc i->j iff some N_w[i][j] != 0"""
    G = [[False] * t for _ in range(t)]
    for Ns in Ns_list:
        for M in Ns.values():
            for i in range(t):
                for j in range(t):
                    if M[i][j]: G[i][j] = True
    return G


def on_no_cycle(G):
    """vertices lying on no directed cycle (self-loop counts as a cycle)"""
    t = len(G)
    reach = [[G[i][j] for j in range(t)] for i in range(t)]
    for k in range(t):
        rk = reach[k]
        for i in range(t):
            if reach[i][k]:
                ri = reach[i]
                for j in range(t):
                    if rk[j]: ri[j] = True
    return [i for i in range(t) if not reach[i][i]], reach


def has_cycle_cover(G):
    """perfect matching rows->cols in the support (Frobenius-Koenig: none <=> structurally singular)"""
    t = len(G); match = [-1] * t
    def aug(i, seen):
        for j in range(t):
            if G[i][j] and not seen[j]:
                seen[j] = True
                if match[j] < 0 or aug(match[j], seen):
                    match[j] = i; return True
        return False
    return sum(aug(i, [False] * t) for i in range(t)) == t
