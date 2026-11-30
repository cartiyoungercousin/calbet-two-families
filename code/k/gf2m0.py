"""M_0(x) with beta = 1 and a' = 1_Z (Z ⊆ K) over GF(2).  Entries:
  diag: |Z| mod 2 on Pi, 1 on alpha/beta;  x'-arcs (Pi->al, be->Pi): 1;  x-arcs {x,u} (Pi->be, al->Pi, al->be): [u in Z]."""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam


def det2(rows, n):
    rows = list(rows)
    for c in range(n):
        p = next((r for r in range(c, n) if rows[r] >> c & 1), None)
        if p is None:
            return 0
        rows[c], rows[p] = rows[p], rows[c]
        for r in range(c + 1, n):
            if rows[r] >> c & 1:
                rows[r] ^= rows[c]
    return 1


def partner_map(fam):
    pm = {}
    for t in fam.Tset:
        u, w = sorted(t); pm[u] = w; pm[w] = u
    return pm


def structure(fam, x):
    """returns hard list, cls, base rows (x'-arcs + alpha/beta diag), xarc[u] = list of (row, col)"""
    pm = partner_map(fam); xp = pm[x]; P = frozenset((x, xp))
    cl = []
    for i in range(fam.m):
        if fam.T[i] == P: cl.append("Pi")
        elif x in fam.S[i] and xp in fam.C[i]: cl.append("al")
        elif x in fam.C[i] and xp in fam.S[i]: cl.append("be")
        else: cl.append("o")
    hard = [i for i in range(fam.m) if cl[i] != "o"]
    idx = {i: k for k, i in enumerate(hard)}
    h = len(hard)
    base = [0] * h; xarc = {}; pis = []
    for i in hard:
        a = idx[i]
        if cl[i] == "Pi": pis.append(a)
        else: base[a] |= 1 << a
        for j in hard:
            if i == j: continue
            W = fam.W(i, j)
            if len(W) != 2: continue
            ci, cj = cl[i], cl[j]
            if x in W and (ci, cj) in (("Pi", "be"), ("al", "Pi"), ("al", "be")):
                (u,) = W - {x}; xarc.setdefault(u, []).append((a, idx[j]))
            elif xp in W and (ci, cj) in (("Pi", "al"), ("be", "Pi")):
                base[a] |= 1 << idx[j]
    return hard, cl, base, xarc, pis, [w for w in fam.X if w not in P]


def det_Z(st, Z):
    hard, cl, base, xarc, pis, K = st
    rows = list(base)
    if len(Z) % 2:
        for a in pis: rows[a] ^= 1 << a
    for u in Z:
        for a, b in xarc.get(u, ()):
            rows[a] ^= 1 << b
    return det2(rows, len(hard))


def good_Z(fam, x, first=True):
    st = structure(fam, x); K = st[5]
    out = []
    for mask in range(1, 1 << len(K)):
        Z = [K[k] for k in range(len(K)) if mask >> k & 1]
        if det_Z(st, Z):
            if first: return Z
            out.append(Z)
    return None if first else out
