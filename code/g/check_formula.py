"""Check of the n+1 formula (CALBET_G.md section 1) against the referee's meet matrix rmat.Ctx.
With v(r) := det phi(X - r) and G(u,w) := F(phi u, phi w), the referee's M equals
G(W_ij) v(r_ij) on arcs, 0 when |A_i & B_j| >= 3, G(T_i) v(r_i) on the diagonal -- exactly.
Uses the referee's own field (rgf) only.  Usage: py check_formula.py [per_set]"""
import sys, random, json
from gcommon import load_set, S, elems
import rmat, rgf
from rfam import Fam


def check(items, a, b, rng):
    s = S(items); n = s.n; N = s.N
    phi = rmat.random_phi(rng, N, n); F = rmat.random_F(rng, n)
    Mref = rmat.Ctx(Fam(items), a, b, phi).M(F)
    v = [rmat.det_cols([phi[z] for z in range(N) if z != r], n) for r in range(N)]
    def G(W):
        u, w = elems(W); return rmat.Fval(F, phi[u], phi[w])
    bad = 0
    for i in range(s.m):
        for j in range(s.m):
            if i == j:
                mine = rgf.mul(G(s.T[i]), v[s.r[i]])
            elif (i, j) in s.arcs:
                W, r = s.arcs[(i, j)]; mine = rgf.mul(G(W), v[r])
            else:
                mine = 0
            bad += mine != Mref[i][j]
    return bad, s.m * s.m


if __name__ == "__main__":
    per = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    rng = random.Random(7)
    tot = dict(fams=0, entries=0, mismatches=0)
    for which in ("np1", "pm", "cex", "pmnodisj"):
        fams = load_set(which)
        rng.shuffle(fams)
        for name, items, a, b in fams[:per]:
            if len(items) > 60:
                continue
            bad, ent = check(items, a, b, rng)
            tot["fams"] += 1; tot["entries"] += ent; tot["mismatches"] += bad
    print(json.dumps(tot))
