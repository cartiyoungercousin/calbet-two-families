"""J: regime alpha, e = 2 (O = {x, y} non-U, K = X \\ O contains U).  Per SCC block C of D_K
(C consists of xy-items (x in S, y in C) and yx-items), the explicit entry formulas (CALBET_J sec. 3):
  diag  i : g_{T_i} (p_x ^ p_y)(R_i)
  xy->yx pair arc (a'_i & b'_j = {w}, r = K - a'_i - b'_j): sum_{u ~ w} g_{uw} p_x(u) p_x(r)
  xy->yx singleton arc (a'_i, b'_j partition K):  sum_{P in T crossing a'_i} g_P p_x(P1) p_x(P2)
  (yx->xy: the same with y).
The formulas are first checked against the literal meet matrix.  Then the one-sided test (OSIT):
some S subset of K meeting every R_i (i in C) such that no monomial of an x-entry (resp. y-entry)
has both its p-points in S, with g restricted to T_C = {T_l : l in C}.  Then p_x supported on S kills
every x-entry, the block is triangular (only y-arcs, which go one way) with nonzero diagonal.
A weaker test (OSIT-tri) only asks that the surviving arcs be acyclic.
Usage: py osit.py OUT.jsonl  (runs the cores with |U| <= n, e = 2, and saved random families)"""
import sys, json, random, glob
from itertools import combinations
import numpy as np
from jlib import *


def block_entries(I, K, C, TC):
    """symbolic supports: dict (i,j) -> list of (P, frozenset of p-points, side)."""
    O = el(I.X & ~K); x, y = O
    ent = {}
    typ = {}
    for i in C:
        if (I.S[i] >> x) & 1 and (I.Cc[i] >> y) & 1: typ[i] = "xy"
        elif (I.S[i] >> y) & 1 and (I.Cc[i] >> x) & 1: typ[i] = "yx"
        else: raise AssertionError("block item not split")
    for i in C:
        for j in C:
            if i == j: continue
            W = I.items[i][0] & I.items[j][1]
            if pc(W) > 2 or not (W & ~K): continue
            z = x if typ[i] == "xy" else y
            assert typ[j] != typ[i] and (W >> z) & 1
            aK = I.items[i][0] & K; bK = I.items[j][1] & K
            mons = []
            if pc(W) == 2:
                w = el(W & K)[0]; r = el(K & ~(aK | bK)); assert len(r) == 1; r = r[0]
                for P in TC:
                    if (P >> w) & 1:
                        u = el(P & ~(1 << w))[0]; mons.append((P, frozenset([u, r])))
            else:
                assert aK | bK == K and not (aK & bK)
                for P in TC:
                    if pc(P & aK) == 1: mons.append((P, frozenset(el(P))))
            ent[(i, j)] = (z, mons)
    return typ, ent


def formula_check(I, K, C, rng):
    """compare formulas with the literal meet matrix at a random point (g on all T-pairs)."""
    O = el(I.X & ~K); x, y = O
    phi, pos = phiK(I, K, rng)
    F = F_on(I, K, pos, rng)
    M = meet_literal(R.Fam(I.items), phi, F)
    gv = {P: int(F[pos[el(P)[0]], pos[el(P)[1]]]) for P in I.Tset}
    px = {u: int(phi[pos[u], x]) for u in el(K)}; py = {u: int(phi[pos[u], y]) for u in el(K)}
    p = {x: px, y: py}
    typ, ent = block_entries(I, K, C, I.Tset)
    for i in C:
        r, s = el(I.Rm[i]); v = smul(gv[I.T[i]], smul(px[r], py[s]) ^ smul(px[s], py[r]))
        if v != int(M[i, i]): return False
        for j in C:
            if i == j: continue
            if (i, j) in ent:
                z, mons = ent[(i, j)]; v = 0
                for P, pts in mons:
                    pts = list(pts)
                    t = smul(p[z][pts[0]], p[z][pts[1]]) if len(pts) == 2 else smul(p[z][pts[0]], p[z][pts[0]])
                    v ^= smul(gv[P], t)
                if v != int(M[i, j]): return False
            elif M[i, j]: return False
    return True


def osit(I, K, C):
    TC = sorted(set(I.T[l] for l in C))
    typ, ent = block_entries(I, K, C, TC)
    O = el(I.X & ~K); Kl = el(K)
    Rs = [I.Rm[i] for i in C]
    best = None
    for z in O:
        monsz = [pts for (zz, mons) in ent.values() if zz == z for P, pts in mons]
        for k in range(1, len(Kl) + 1):
            for Sg in combinations(Kl, k):
                S = bm(Sg)
                if not all(Rr & S for Rr in Rs): continue
                if all(not all((S >> u) & 1 for u in pts) for pts in monsz):
                    return dict(z=z, S=list(Sg))
    return None


def osit_tri(I, K, C):
    """p_z supported on S for one z; surviving arcs must be acyclic."""
    TC = sorted(set(I.T[l] for l in C))
    typ, ent = block_entries(I, K, C, TC)
    O = el(I.X & ~K); Kl = el(K); idx = {v: t for t, v in enumerate(C)}
    Rs = [I.Rm[i] for i in C]
    for z in O:
        for k in range(1, len(Kl) + 1):
            for Sg in combinations(Kl, k):
                S = bm(Sg)
                if not all(Rr & S for Rr in Rs): continue
                arcs = []
                for (i, j), (zz, mons) in ent.items():
                    if not mons: continue
                    if zz == z and all(all((S >> u) & 1 for u in pts) is False for P, pts in mons):
                        continue
                    arcs.append((idx[i], idx[j]))
                if R.acyclic(len(C), arcs) is not None:
                    return dict(z=z, S=list(Sg))
    return None


if __name__ == "__main__":
    rng = random.Random(4); out = open(sys.argv[1], "w")
    fams = [(nm, it) for nm, it in load_excess() if pc(Info(it).U) <= Info(it).n and Info(it).e == 2]
    for f in sorted(glob.glob(os.path.join(HERE, "logs", "ga_*_2_*.jsonl"))):
        for t, l in enumerate(open(f)):
            r = json.loads(l)
            if "items" in r:
                fams.append((os.path.basename(f) + "#%d" % t, R.norm([(bm(A), bm(B)) for A, B in r["items"]])))
    from collections import Counter
    agg = Counter()
    for nm, it in fams:
        I = Info(it)
        for ex in combinations(el(I.X & ~I.U), I.n - pc(I.U)):
            K = I.U | bm(ex)
            comps = [c for c in sccs(I.m, I.DK(K)) if len(c) > 1]
            for C in comps:
                assert formula_check(I, K, C, rng)
                a = osit(I, K, C)
                b = a if a else osit_tri(I, K, C)
                agg[(a is not None, b is not None)] += 1
                rec = dict(name=nm, K=el(K), C=C, size=len(C), osit=a, tri=b)
                out.write(json.dumps(rec) + "\n")
    print("(OSIT, OSIT-tri):", dict(agg))
