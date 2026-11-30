"""J: class structure of the T_K-top matrix N_K in regime alpha (K >= U, outside points non-U).
Every entry is linear in the T-variables g_P:  N_ij = sum_P g_P c^P_ij(p).  The exact class support
L_ij = {P : c^P_ij != 0} is read off from the literal meet matrix with F = e_P^* (one class at a time)
at a random outside point p (two independent draws; a class counts if nonzero at either).
For every SCC block C of D_K:
  - sep  : arcs (i,j) inside C whose support meets T_C = {T_l : l in C} form an acyclic digraph
           (=> the weighting w = 1 on T_C, 0 elsewhere has the identity as unique top assignment);
  - O3x  : some class weighting (random search) has the identity as unique max-weight assignment.
Usage: py classw.py OUT.jsonl [sources...]  sources: cores | ga (random families saved with items)"""
import sys, json, random, glob
from itertools import combinations
import numpy as np
from scipy.optimize import linear_sum_assignment
from jlib import *


def class_mats(I, K, rng, draws=2):
    TK = [P for P in I.Tset if P & ~K == 0]
    fam = R.Fam(I.items)
    sup = {}
    for d in range(draws):
        phi, pos = phiK(I, K, rng)
        for P in TK:
            F = F_on(I, K, pos, rng, support=[P], gvals={P: 1})
            M = meet_literal(fam, phi, F)
            nz = np.argwhere(M != 0)
            for i, j in nz:
                sup.setdefault((int(i), int(j)), set()).add(P)
    return TK, sup


def unique_identity(C, sup, w):
    """identity unique max-weight assignment on block C, entry weight = max class weight."""
    k = len(C); NEG = -1e9
    Wm = np.full((k, k), NEG)
    for a, i in enumerate(C):
        for b, j in enumerate(C):
            if (i, j) in sup:
                Wm[a, b] = max(w[P] for P in sup[(i, j)])
    V = sum(Wm[a, a] for a in range(k))
    if V <= NEG / 2: return False
    for a in range(k):
        W2 = Wm.copy(); W2[a, a] = NEG
        r, c = linear_sum_assignment(-W2)
        if W2[r, c].sum() >= V - 1e-9: return False
    return True


def analyse(I, K, rng, tries=300):
    arcs = I.DK(K); comps = [c for c in sccs(I.m, arcs) if len(c) > 1]
    if not comps: return dict(blocks=0)
    TK, sup = class_mats(I, K, rng)
    out = dict(blocks=len(comps), sizes=[len(c) for c in comps], sep=True, o3x=True, diag_ok=True)
    for C in comps:
        TC = set(I.T[l] for l in C)
        for l in C:
            if sup.get((l, l), set()) != {I.T[l]}:
                out["diag_ok"] = False
        sarcs = [(i, j) for i in C for j in C if i != j and (i, j) in sup and sup[(i, j)] & TC]
        idx = {v: t for t, v in enumerate(C)}
        sep = R.acyclic(len(C), [(idx[i], idx[j]) for i, j in sarcs]) is not None
        if not sep: out["sep"] = False
        ok = sep
        if not ok:
            cls = sorted(set().union(*[sup.get((i, j), set()) for i in C for j in C]))
            for t in range(tries):
                w = {P: rng.randint(0, 4) for P in cls}
                if t % 3 == 0:
                    for P in TC: w[P] += 3
                if unique_identity(C, sup, w): ok = True; break
        if not ok: out["o3x"] = False
    return out


if __name__ == "__main__":
    rng = random.Random(11); out = open(sys.argv[1], "w"); srcs = sys.argv[2:] or ["cores"]
    fams = []
    if "cores" in srcs:
        fams += [(nm, it) for nm, it in load_excess() if pc(Info(it).U) <= Info(it).n]
    if "ga" in srcs:
        for f in sorted(glob.glob(os.path.join(HERE, "logs", "ga_*.jsonl"))):
            for t, l in enumerate(open(f)):
                r = json.loads(l)
                if "items" in r and r.get("maxscc", 0) >= 4:
                    fams.append((os.path.basename(f) + "#%d" % t, R.norm([(bm(A), bm(B)) for A, B in r["items"]])))
    from collections import Counter
    agg = Counter()
    for nm, it in fams:
        I = Info(it)
        for ex in combinations(el(I.X & ~I.U), I.n - pc(I.U)):
            K = I.U | bm(ex)
            r = analyse(I, K, rng)
            if r["blocks"] == 0: agg["acyclic"] += 1; continue
            agg[("sep", r["sep"], "o3x", r["o3x"], "diag", r["diag_ok"])] += 1
            r.update(name=nm, K=el(K), m=I.m, e=I.e)
            out.write(json.dumps(r) + "\n"); out.flush()
    for k, v in agg.items(): print(k, v)
