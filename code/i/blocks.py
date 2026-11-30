"""Coordinator's block question for M_0(x) (CALBET_I.md section 7).
For each saturated family and orientation x:
 (a) number of nonzero cross entries of M_0 between the classes Pi, alpha, beta, by direction;
     whether M_0 is block-triangular for some order of the three classes;
     whether det M_0 == det(diagonal blocks) (= sigma^|Pi| * prod beta_T);
 (b) the diagonal blocks: Pi-Pi, alpha-alpha, beta-beta off-diagonal entries (expected none);
     the P6-reduced families alpha' = (A-x, B-x'), beta' = (A-x', B-x) on K = X-P:
     valid?  U(alpha') = K?  T-graph a perfect matching of K?  generic Lemma-N det on K nonzero?
     number of alpha' arcs (pairs inside K) -- all of them get h = 0 in the pair-star space.
Usage: py blocks.py N"""
import sys, random
from itertools import permutations
import numpy as np
from icommon import *
from m0test import M0, classes
import rfam
from rfam import Fam
from collections import Counter


def reduced(items, cl, x, xp, which):
    out = []
    for (A, B), c in zip(items, cl):
        if c == which:
            if which == "a":
                out.append((A & ~(1 << x), B & ~(1 << xp)))
            else:
                out.append((A & ~(1 << xp), B & ~(1 << x)))
    return out


def lemmaN_generic(items, rng):
    """det M != 0 at a generic (G,v) on the family's own ground set (relabelled), if |X| = n+1."""
    it, a, b = norm(items)
    s = S(it) if is_np1(it) else None
    if s is None:
        return None
    G, v, _, _ = generic_Gv(s.N, rng)
    return gf.det(M_of(s, G, v)) != 0


if __name__ == "__main__":
    rng = random.Random(0)
    fams = load_sat(); random.Random(1).shuffle(fams)
    c = Counter()
    for name, items, a, b in fams[:int(sys.argv[1])]:
        s = S(items); pm = partner_map(s)
        for x in range(s.N):
            xp = pm[x]
            M, cc = M0(s, items, x, xp, rng)
            cl = classes(s, items, x, xp)
            H = [i for i in range(s.m) if cl[i] != "o"]; lab = [cl[i] for i in H]
            cross = Counter()
            for p in range(len(H)):
                for q in range(len(H)):
                    if p != q and M[p, q]:
                        cross[lab[p] + lab[q]] += 1
            for k in ("PP", "aa", "bb"):
                c["diagblock_offdiag_" + k] += cross.get(k, 0)
            dirs = {k for k in cross}
            tri = any(all((o.index(k[0]) <= o.index(k[1])) for k in dirs) for o in permutations("Pab"))
            c["fam_x"] += 1; c["block_triangular"] += tri
            dg = 1
            for p in range(len(H)):
                dg = gf.mul(dg, int(M[p, p]))
            c["det==prod(diag blocks)"] += gf.det(M) == dg
            c["has PiA&APi cross"] += bool(cross.get("Pa")) and bool(cross.get("aP"))
            if x < xp:   # P6 reductions once per T-pair
                for w in ("a", "b"):
                    red = reduced(items, cl, x, xp, w)
                    if not red:
                        c["red_empty"] += 1; continue
                    c["red_total"] += 1
                    c["red_valid"] += rfam.valid(Fam(red))
                    Xr = Ur = 0
                    for A, B in red:
                        Xr |= A | B; Ur |= A & B
                    K = s.X & ~((1 << x) | (1 << xp))
                    c["red_on_K(|X'|=n'+1)"] += Xr == K
                    c["red_U=K"] += Ur == K
                    rs = S(norm(red)[0]) if is_np1(norm(red)[0]) else None
                    if rs is not None:
                        c["red_np1_U=X"] += 1
                        c["red_PM"] += is_pm(rs)
                        c["red_arcs_inside_K"] += len(rs.arcs)
                        c["red_lemmaN_generic"] += lemmaN_generic(red, rng)
    for k, v in sorted(c.items()):
        print(k, v)
