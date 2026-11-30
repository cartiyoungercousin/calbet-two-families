"""Agent M: Conjecture T / Lemma K4 check on every stored family.

For every orientation x with generic det M_0(x) == 0 (tested via the walk-built pencil of tlib):
  t, generic rank of S, dim span{N_w} vs the dimension hypotheses of the cited theorems,
  zero-diagonal set Z^x, the set A^x of Pi items on no cycle of the support digraph G(S^x)
  (type A at p  <=>  p in A^x, proved by hand in CALBET_M §2), structural (Frobenius-Koenig)
  singularity, and the compression found by k/pencil.analyse.
For every T-pair failing at both orientations: Conjecture T holds iff A^x ∩ A^x' != {}.
Lemma K4 test: for each p in A^x ∩ A^x', F' = (F \\ Pi_P) ∪ {p} must fail at both orientations;
tested with the referee-4 M_0 (itools.M0) and r4lib.det, i.e. an implementation independent of tlib.
Also cross-checks tlib's N_w against the elimination Schur complement of k/schurdiag on one draw.
usage: tcheck.py [name-substring] > log"""
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "k")); sys.path.insert(0, os.path.join(HERE, "..", "referee4"))
import tlib
from tlib import pencil, combo, rand_beta, fails, support, on_no_cycle, has_cycle_cover, fz
from r4lib import Fam, det, rank, rnd
import itools
from itools import M0, pair
from schurdiag import schur
import pencil as kpencil

rng = random.Random(2026)
sub = sys.argv[1] if len(sys.argv) > 1 else ""


def ref_fails(items, x, pmap):
    fam = Fam([(sorted(A), sorted(B)) for A, B in items])
    itools.partner = lambda f_, u: pmap[u]
    for _ in range(2):
        K = [w for w in fam.X if w not in (x, pmap[x])]
        M, hard, cl = M0(fam, x, {w: rnd(rng) for w in K}, {pair(w, pmap[w]): rnd(rng) for w in K})
        if not any(cl[h] == "Pi" for h in hard): return False
        if det(M): return False
    return True


def crosscheck(items, x, pmap):
    """tlib N_w vs schurdiag.schur(M0(e_w)) at one beta"""
    fam = Fam([(sorted(A), sorted(B)) for A, B in items])
    itools.partner = lambda f_, u: pmap[u]
    beta = rand_beta(pmap, rng)
    Pi, K, Ns = pencil(items, x, pmap, beta)
    bet2 = {pair(u, pmap[u]): beta[fz((u, pmap[u]))] for u in pmap}
    for w in K:
        Mw, hard, cl = M0(fam, x, {u: int(u == w) for u in K}, bet2)
        Sw, pis = schur(Mw, hard, cl)
        if Sw != Ns[w]: return False
    return True


def analyse_x(items, x, pmap):
    draws = [pencil(items, x, pmap, rand_beta(pmap, rng)) for _ in range(2)]
    Pi, K, Ns = draws[0]
    t = len(Pi)
    gr = max(rank(combo(Ns, K, {w: rnd(rng) for w in K})) for _ in range(3))
    flat = [[v for row in Ns[w] for v in row] for w in K]
    dspan = rank(flat)
    G = support([d[2] for d in draws], t)
    acyc, reach = on_no_cycle(G)
    Z = [i for i in range(t) if not G[i][i]]
    fk = not has_cycle_cover(G)
    comp = kpencil.analyse([Ns[w] for w in K], t)
    r = t - 1
    return dict(x=x, t=t, generic_rank=gr, dim_span=dspan, nK=len(K),
                AL_threshold=r * t - r + 1, FLR_threshold=t * t - 2 * t + 3, Dieudonne_max=t * (t - 1),
                Z=[Pi[i] for i in Z], acyclic=[Pi[i] for i in acyc], structurally_singular=fk,
                comp=comp["compression"], common_left=comp["common_left_kernel"], common_right=comp["common_right_kernel"],
                V_coord=comp["V_coordinate"], W_coord=comp["W_coordinate"])


fams = tlib.load_all()
cc_done = 0
for name, items, pmap in fams:
    if sub not in name: continue
    pairs = sorted({tuple(sorted((u, pmap[u]))) for u in pmap})
    res = {}
    for x in sorted(pmap):
        if not fails(items, x, pmap, rng): continue
        if cc_done < 6:
            ok = crosscheck(items, x, pmap); cc_done += 1
            print(json.dumps(dict(crosscheck=name, x=x, agree=ok)), flush=True)
        res[x] = analyse_x(items, x, pmap)
        print(json.dumps(dict(fam=name, m=len(items), **res[x])), flush=True)
    for (x, xp) in pairs:
        if x in res and xp in res:
            common = sorted(set(res[x]["acyclic"]) & set(res[xp]["acyclic"]))
            k4 = []
            for p in common:
                Pi, _, _ = tlib.classes(items, x, pmap)
                Fp = [it for i, it in enumerate(items) if i not in Pi or i == p]
                k4.append(dict(p=p, Fprime_m=len(Fp), fails_x=ref_fails(Fp, x, pmap), fails_xp=ref_fails(Fp, xp, pmap),
                               fails_x_tlib=fails(Fp, x, pmap, rng), fails_xp_tlib=fails(Fp, xp, pmap, rng)))
            print(json.dumps(dict(double=name, P=[x, xp], t=res[x]["t"], A_x=res[x]["acyclic"], A_xp=res[xp]["acyclic"],
                                  Z_x=res[x]["Z"], Z_xp=res[xp]["Z"], T_holds=bool(common), K4=k4)), flush=True)
print("done", flush=True)
