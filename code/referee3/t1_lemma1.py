"""Item 1, Lemma 1: for |X| = n+1, U = X, the literal (G3) meet matrix equals c * [G(W_ij) v(r_ij)]
with G = phi^T F phi and v spanning ker phi.  Also checks |A_i & B_j| >= 2 off the diagonal, and the
converse construction (G, v) -> (phi, F)."""
import sys, random, json, numpy as np
from r3lib import *

rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
sets = {k: load(k) for k in ("np1", "pm", "cex", "pmnodisj")}
fams = []
for k, L in sets.items():
    L = [x for x in L if Fam(x[1]).np1UX]
    rng.shuffle(L)
    fams += [(k, nm, it) for nm, it in L[: (15 if k in ("np1", "pm") else 5)]]
stats = dict(fams=0, entries=0, mism=0, small_int=0, conv_ok=0, invalid=0)
for k, nm, it in fams:
    fam = Fam(it)
    if not valid_literal(it):
        stats["invalid"] += 1; continue
    for i, (Ai, _) in enumerate(it):
        for j, (_, Bj) in enumerate(it):
            if i != j and pc(Ai & Bj) < 2:
                stats["small_int"] += 1
    # direction 1: generic (phi, F)
    phi, F = generic_phiF(fam.N, fam.n, rng)
    ns = nullspace(phi); assert ns.shape[0] == 1
    v = ns[0]; G = matmul(matmul(phi.T.copy(), F), phi)
    assert not np.any(matmul(G, v[:, None]))           # G v = 0 holds automatically
    Ml = meet_literal(fam, phi, F); Mf = formula_M(fam, G, v)
    # find c
    c = None
    for i in range(fam.m):
        if Mf[i, i]:
            c = smul(int(Ml[i, i]), inv(int(Mf[i, i]))); break
    stats["entries"] += fam.m * fam.m
    stats["mism"] += int(np.sum(Ml != mul(Mf, c)))
    # direction 2: random (G, v) with G v = 0 built without phi: G = P^T G0 P, P = projection with kernel v
    N = fam.N
    v2 = np.array([rnd(rng) for _ in range(N)], dtype=np.int64)
    G0 = np.zeros((N, N), dtype=np.int64)
    for p, q in combinations(range(N), 2):
        G0[p, q] = G0[q, p] = rnd(rng)
    # P = I + v2 e_0^T / v2_0 : P v2 = v2 + v2 = 0
    P = np.eye(N, dtype=np.int64)
    iv = inv(int(v2[0]))
    for u in range(N):
        P[u, 0] ^= smul(int(v2[u]), iv)
    G2 = matmul(matmul(P.T.copy(), G0), P)
    for u in range(N): G2[u, u] = 0
    assert not np.any(matmul(G2, v2[:, None]))
    phi2, F2 = phiF_from_Gv(G2, v2, rng)
    Ml2 = meet_literal(fam, phi2, F2); Mf2 = formula_M(fam, G2, v2)
    c2 = None
    for i in range(fam.m):
        if Mf2[i, i]:
            c2 = smul(int(Ml2[i, i]), inv(int(Mf2[i, i]))); break
    stats["entries"] += fam.m * fam.m
    stats["mism"] += int(np.sum(Ml2 != mul(Mf2, c2)))
    stats["conv_ok"] += 1
    stats["fams"] += 1
print(json.dumps(stats))
