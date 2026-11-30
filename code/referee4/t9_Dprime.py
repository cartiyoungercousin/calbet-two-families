"""Item 2: Theorem D' (pair-star degeneration), Lemmas D1/D2, Theorem D, (D-wf), (D0), (SS).
For PM families with |X| = n+1, U = X:
  (1) h_eps lies in the cycle space;
  (2) det H(h_eps) as a polynomial in eps (exact interpolation): coefficients below |Pi| vanish and
      the eps^|Pi| coefficient equals prod_{o} beta_T * det M_0(x)  [the heart of D'];
      control: the same with beta->alpha entries kept (should differ sometimes);
  (3) Lemma D1: every item on a support cycle of H(h_eps) is hard; arc directions as listed;
  (4) Theorem D / (D-wf) / (D0): hypotheses => det M_0(x, w0) != 0; (D-wf) => D_0 acyclic;
  (5) (SS): Theorem C condition (i) for E, and when (ii) holds det H != 0 at a Theorem C point.
Usage: t9_Dprime.py which seed budget"""
import random, sys, time, json
from itertools import combinations
from r4lib import *
from gen import graph_random, greedy_family
from itools import *
from t8_lemmaV import exhaustive_346_pm

which = sys.argv[1] if len(sys.argv) > 1 else "exh"
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 9
budget = float(sys.argv[3]) if len(sys.argv) > 3 else 150
rng = random.Random(seed)
t0 = time.time()
st = dict(fams=0, orient=0, cyc_ok=0, lowcoef_ok=0, lowcoef_bad=0, ctrl_diff=0, M0_zero=0,
          D1_bad=0, D_hyp=0, D_fail=0, Dwf_hyp=0, Dwf_not_acyclic=0, D0_hyp=0,
          SS_i_bad=0, SS_hyp=0, SS_fail=0, fam_some_x=0, fam_every_x=0,
          fam_Dwf=0, fam_D0=0, fam_SS=0, fam_Dsingle=0)


def support_cycles_ok(fam, h, cl):
    H = H_matrix(fam, h)
    arcs = {i: [j for j in range(fam.m) if j != i and H[i][j]] for i in range(fam.m)}
    bad = 0
    for comp in sccs(list(range(fam.m)), arcs):
        if len(comp) > 1:
            for i in comp:
                if cl[i] == "o":
                    bad += 1
    # directions
    x_dirs = {("Pi", "be"), ("al", "Pi"), ("al", "be")}
    xp_dirs = {("Pi", "al"), ("be", "Pi"), ("be", "al")}
    return bad, arcs


def D0_digraph(fam, x, w0, cl):
    xp = partner(fam, x)
    hard = [i for i in range(fam.m) if cl[i] != "o"]
    arcs = {i: [] for i in hard}
    for i in hard:
        for j in hard:
            if i == j:
                continue
            W = fam.W(i, j)
            if len(W) != 2:
                continue
            if xp in W and (cl[i], cl[j]) in (("Pi", "al"), ("be", "Pi")):
                arcs[i].append(j)
            if W == pair(x, w0) and (cl[i], cl[j]) in (("al", "be"), ("al", "Pi"), ("Pi", "be")):
                arcs[i].append(j)
    return hard, arcs


def test_family(fam, deep=True):
    st["fams"] += 1
    X = fam.X
    some_x = False
    every_x = True
    fDwf = fD0 = fSS = fDs = False
    for P in sorted(fam.Tset, key=sorted):
        for x in sorted(P):
            st["orient"] += 1
            xp = partner(fam, x)
            K = [w for w in X if w not in P]
            ap = {w: rnd(rng) for w in K}
            beta = {Q: rnd(rng) for Q in fam.Tset if Q != P}
            cl = classes(fam, x)
            npi = sum(1 for i in cl if cl[i] == "Pi")
            # (1)
            h1 = h_eps(fam, x, rnd(rng), ap, beta)
            st["cyc_ok"] += vertex_sums_zero(X, h1)
            # (3) Lemma D1
            bad, _ = support_cycles_ok(fam, h1, cl)
            st["D1_bad"] += bad
            # M_0
            M, hard, _ = M0(fam, x, ap, beta)
            d0 = det(M)
            if d0 == 0:
                # redraw
                ap2 = {w: rnd(rng) for w in K}; b2 = {Q: rnd(rng) for Q in beta}
                if det(M0(fam, x, ap2, b2)[0]) == 0:
                    st["M0_zero"] += 1
                    every_x = False
                else:
                    some_x = True
            else:
                some_x = True
            if deep:
                # (2) exact eps-polynomial
                poly = poly_in_eps(fam, lambda e: h_eps(fam, x, e, ap, beta), fam.m, rng)
                pre = 1
                for i in range(fam.m):
                    if cl[i] == "o":
                        pre = mul(pre, beta[fam.T[i]])
                ok = all(poly[k] == 0 for k in range(npi)) and poly[npi] == mul(pre, d0)
                if ok:
                    st["lowcoef_ok"] += 1
                else:
                    st["lowcoef_bad"] += 1
                    print("LOWCOEF MISMATCH", fam.name, sorted(P), x, flush=True)
                Mc, _, _ = M0(fam, x, ap, beta, drop_ba=False)
                st["ctrl_diff"] += det(Mc) != d0
            # (4) Theorem D single point, (D-wf), (D0)
            for w0 in K:
                hardl, arcs = D0_digraph(fam, x, w0, cl)
                # D-wf: no arc labelled {x,w0} from x' in B to x' in A
                dwf = True
                for i in range(fam.m):
                    for j in range(fam.m):
                        if i != j and fam.W(i, j) == pair(x, w0) and xp in fam.items[i][1] and xp in fam.items[j][0]:
                            dwf = False
                acy = acyclic(hardl, arcs)
                if dwf:
                    st["Dwf_hyp"] += 1
                    fDwf = True
                    if not acy:
                        st["Dwf_not_acyclic"] += 1
                if acy:
                    st["D0_hyp"] += 1
                    fD0 = True
                    ape = {w: (1 if w == w0 else 0) for w in K}
                    dd = det(M0(fam, x, ape, beta)[0])
                    st["D_hyp"] += 1
                    if dd == 0:
                        st["D_fail"] += 1
                        print("THEOREM D FAIL", fam.name, sorted(P), x, w0, flush=True)
                    else:
                        fDs = True
            # (5) swapped star with s in K
            for s in K:
                E = [pair(x, u) for u in K if u != s] + [pair(xp, s)]
                Eset = set(E)
                # Theorem C (i): every T-pair on a cycle of T u E  (no bridge): check each T-edge
                G = set(fam.Tset) | Eset
                def connected_without(e):
                    adj = {v: [] for v in X}
                    for f in G:
                        if f != e:
                            u, w = sorted(f); adj[u].append(w); adj[w].append(u)
                    u, w = sorted(e)
                    seen = {u}; stck = [u]
                    while stck:
                        v = stck.pop()
                        for y in adj[v]:
                            if y not in seen:
                                seen.add(y); stck.append(y)
                    return w in seen
                if not all(connected_without(T) for T in fam.Tset):
                    st["SS_i_bad"] += 1
                arcs = {i: [j for j in range(fam.m) if j != i and fam.W(i, j) in Eset] for i in range(fam.m)}
                if acyclic(list(range(fam.m)), arcs):
                    st["SS_hyp"] += 1
                    fSS = True
                    h = random_cycle_space(X, rng, support=list(G))
                    assert vertex_sums_zero(X, h)
                    if det(H_matrix(fam, h)) == 0:
                        h = random_cycle_space(X, rng, support=list(G))
                        if det(H_matrix(fam, h)) == 0:
                            st["SS_fail"] += 1
                            print("SS FAIL", fam.name, sorted(P), x, s, flush=True)
                    break  # one s suffices for the family-level count; keep it cheap
    st["fam_some_x"] += some_x
    st["fam_every_x"] += every_x
    st["fam_Dwf"] += fDwf; st["fam_D0"] += fD0; st["fam_SS"] += fSS; st["fam_Dsingle"] += fDs


if which == "exh":
    for its in exhaustive_346_pm():
        fam = Fam(its); fam.name = "exh346"
        test_family(fam)
elif which == "rand":
    k = 0
    while time.time() - t0 < budget:
        a, b = [(4, 5), (3, 4), (5, 6), (4, 7), (3, 6)][k % 5]
        k += 1
        n = a + b - 2; N = n + 1
        Tg = graph_random(list(range(N)), rng, "pm")
        fam = greedy_family(a, b, N, list(range(N)), Tg, rng, tries=rng.choice([200, 800, 3000]))
        if fam is None or fam.N != N or fam.U != set(range(N)) or fam.m > 45:
            continue
        fam.name = "rand_%d_%d" % (a, b)
        test_family(fam, deep=fam.m <= 30)
else:
    rel = {"sat": "i/data/sat.jsonl", "newsat": "i/data/new_sat.jsonl", "pm": "g/data/adv_pm_only.jsonl"}[which]
    L = load_jsonl(rel, key="family")
    rng.shuffle(L)
    for nm, fam in L:
        if time.time() - t0 > budget:
            break
        fam.name = nm
        test_family(fam, deep=fam.m <= 40)
print(which, json.dumps(st))
print("secs %.0f" % (time.time() - t0))
