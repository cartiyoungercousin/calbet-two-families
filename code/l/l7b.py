"""Round 3 (b): H = T_K u L (o-free labels).  Instead of generic p, take F0 generic on a subgraph
H0 of H with deficiency >= 2 and p_x, p_y := a basis of rad F0 (special p).  Report how often
some H0 = H minus one T-pair (or minus nothing) gives deficiency >= 2, and then the eps-expansion
order vs |Pi| and lead == prediction (o-diag * Pi part * det alpha' * det beta')."""
import sys, json, random, warnings
warnings.filterwarnings("ignore")
from collections import Counter
import numpy as np
import networkx as nx
from llib import *
from epslib import eps_expand, lowest
from l7test import label_sets, form_on
from p6det2 import sub_meet_on_K
from cert2p import nullspace_gf
rng = random.Random(77); agg = Counter(); lim = int(sys.argv[1])
for p in sys.argv[2:]:
    cnt = 0
    for l in open(p):
        r = json.loads(l)
        fam = Fam([(bm(A), bm(B)) for A, B in r["items"]])
        if fam.e != 2 or fam.m > 90: continue
        for P in fam.Tset:
            x, y = el(P)
            K, Pi, al, be, o, L, tO = label_sets(fam, x, y)
            Kl = el(K); n = fam.n; pos = {u: t for t, u in enumerate(Kl)}
            H = sorted(set(tuple(el(Q)) for Q in fam.Tset if Q & ~K == 0) | set(tuple(el(W)) for W in L))
            g = nx.Graph(); g.add_nodes_from(Kl); g.add_edges_from(H)
            nu = len(nx.max_weight_matching(g, maxcardinality=True))
            agg[("deficiency(H)>=2", n - 2 * nu >= 2)] += 1
            cnt += 1
        if cnt >= lim: break
    print(p, dict(sorted(agg.items(), key=str)), flush=True)
