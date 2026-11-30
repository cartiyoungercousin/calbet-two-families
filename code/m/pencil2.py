"""Agent M: two-sided compression test for a corank-1 pencil S(a') = sum a'_w N_w.
right: U_R = span of generic kernel vectors; compression from the right iff dim S U_R < dim U_R.
left : U_L likewise for S^T.
Non-compression certificate (proved by hand, CALBET_M section 3): a compression (V, W) with
dim W = dim V - 1 = k - 1 forces U_R in V, S U_R in W, U_L in W^perp, S^T U_L in V^perp, hence
dim(S U_R) + 1 <= k <= t - dim(S^T U_L).  All vectors used are genuine (kernel vectors at points where
rank S = t-1, asserted), so computed dimensions are lower bounds and the certificate is sound
(up to the choice of one random beta, which only makes the space more special).
usage: pencil2.py file.jsonl idx x1,x2 [indep]   (indep: build N_w by referee-4 M_0 + k/schurdiag)"""
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "k")); sys.path.insert(0, os.path.join(HERE, "..", "referee4"))
import tlib
from tlib import fz
from r4lib import rank, rnd, nullspace
import pencil as kp

d = [json.loads(l) for l in open(sys.argv[1])][int(sys.argv[2])]
items = [(fz(A), fz(B)) for A, B in d["family"]]
NX = len(items[0][0]) + len(items[0][1]) - 1
pmap = {}
for A, B in items:
    u, w = sorted(A & B); pmap[u] = w; pmap[w] = u
for u in range(NX): pmap.setdefault(u, u ^ 1)
rng = random.Random(5)
T = kp.transpose
for x in map(int, sys.argv[3].split(",")):
    beta = tlib.rand_beta(pmap, rng)
    Pi, K, Ns = tlib.pencil(items, x, pmap, beta)
    if len(sys.argv) > 4:
        from r4lib import Fam
        import itools
        from schurdiag import schur
        fam = Fam([(sorted(A), sorted(B)) for A, B in items]); itools.partner = lambda f_, u: pmap[u]
        b2 = {itools.pair(u, pmap[u]): beta[fz((u, pmap[u]))] for u in pmap}
        Ns = {}
        for w in K:
            Mw, hard, cl = itools.M0(fam, x, {u: int(u == w) for u in K}, b2)
            Ns[w] = schur(Mw, hard, cl)[0]
        print("  (N_w built independently: referee-4 M_0 + elimination Schur)")
    t = len(Pi); L = [Ns[w] for w in K]
    res = {}
    for side, mats in (("right", L), ("left", [T(M) for M in L])):
        ker = []
        for _ in range(t + 6):
            S = tlib.combo(dict(zip(K, mats)), K, {w: rnd(rng) for w in K})
            ns = nullspace(S, t)
            assert len(ns) == 1, "rank dropped at a sample point"
            ker += ns
        U = kp.span_basis(ker, t)
        img = kp.span_basis([kp.matvec(M, v) for M in mats for v in U], t)
        supp = sorted({i for v in U for i in range(t) if v[i]})
        print(f"x={x} {side}: dim U = {len(U)}, dim S.U = {len(img)}, support(U) = {len(supp)}  ->",
              "compression" if len(img) < len(U) else "no compression from this side", flush=True)
        res[side] = (len(U), len(img))
    lo, hi = res["right"][1] + 1, t - res["left"][1]
    print(f"  x={x}: t={t}; a compression would need {lo} <= k <= {hi}" + ("  => CERTIFIED NOT A COMPRESSION SPACE" if lo > hi else ""), flush=True)
