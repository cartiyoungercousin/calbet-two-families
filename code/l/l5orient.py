"""Orientation (partition-form) specialisation of the PM pair-out block (Theorem L5 candidate).
PM, e = 2, P = {x,y}: orient each T-pair Q of K (head/tail); p_x supported on heads, p_y on tails.
By Lemma V in partition form, det N_{X-P}(F_P) = monomial * det H_sigma(h), h = (h(Q))_Q.
We test det of the J-block at random h for every orientation."""
import sys, json, random, itertools, warnings
warnings.filterwarnings("ignore")
from collections import Counter
import numpy as np
from llib import *
rng = random.Random(55)
agg = Counter()
maxfam = int(sys.argv[1])
for p in sys.argv[2:]:
    nf = 0
    for l in open(p):
        r = json.loads(l)
        fam = Fam([(bm(A), bm(B)) for A, B in r["items"]])
        deg, comps = tgraph_info(fam)
        if fam.e != 2 or not all(v == 1 for v in deg.values()):
            continue
        nf += 1
        if nf > maxfam: break
        fam_ok = False
        for P in fam.Tset:
            x, y = el(P); K = fam.Xm & ~P; O = [x, y]
            J = [i for i, (A, B) in enumerate(fam.items) if (A & P) and (B & P)]
            pairs = [Q for Q in fam.Tset if Q != P]
            Kl = el(K)
            nz = 0; alltrans = 0; tot = 0
            for sig in itertools.product((0, 1), repeat=len(pairs)):
                heads = set()
                for s, Q in zip(sig, pairs):
                    u, w = el(Q); heads.add(u if s == 0 else w)
                X1 = heads | {x}
                trans = all(len(set(el(fam.Xm & ~(fam.items[i][0] | fam.items[i][1]))) & X1) == 1 for i in J)
                Pz = {x: [rnd(rng) if u in heads else 0 for u in Kl], y: [0 if u in heads else rnd(rng) for u in Kl]}
                phi, V, pos, _ = phi_K(fam, K, rng, P=Pz)
                F = rand_alt(fam.n, rng, TK_support(fam, K, pos))
                M = M_of(fam, phi, F, V)
                d = gdet(M[np.ix_(J, J)])
                tot += 1; nz += d != 0; alltrans += trans
            agg[("pair", "some sigma nonzero" if nz else "NO sigma")] += 1
            agg[("pair", "transversal sigma exists" if alltrans else "no transversal sigma")] += 1
            fam_ok |= nz > 0
        agg[("family", "some P,sigma nonzero" if fam_ok else "NONE")] += 1
    print(p, dict(agg), flush=True)
