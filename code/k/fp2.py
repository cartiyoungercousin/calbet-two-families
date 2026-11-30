"""FP_2(P, Z): GF(2) full pair-star certificate.  Z ⊆ K = X - P.  h = 1 on {x,u} (u in Z), on {x',u}
(u not in Z), on every PM edge Q ⊆ K, and h(P) = |Z| mod 2.  h is an even subgraph (vertex sums 0).
Only arcs with labels meeting P survive among hard items; o items are never on cycles (CALBET_I D1).
det_GF2 H_hard(Z) = 1  => det H != 0 => m <= f.   usage: fp2.py file limit"""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam
from gf2m0 import det2, partner_map

def fp2_struct(fam, x):
    pm = partner_map(fam); xp = pm[x]; P = frozenset((x, xp))
    cl = {}
    for i in range(fam.m):
        if fam.T[i] == P: cl[i] = "Pi"
        elif x in fam.S[i] and xp in fam.C[i]: cl[i] = "al"
        elif x in fam.C[i] and xp in fam.S[i]: cl[i] = "be"
    hard = sorted(cl); idx = {i: k for k, i in enumerate(hard)}
    xa, xpa = {}, {}
    for i in hard:
        for j in hard:
            if i == j: continue
            W = fam.W(i, j)
            if len(W) != 2: continue
            if x in W:
                (u,) = W - {x}; xa.setdefault(u, []).append((idx[i], idx[j]))
            elif xp in W:
                (u,) = W - {xp}; xpa.setdefault(u, []).append((idx[i], idx[j]))
    pis = [idx[i] for i in hard if cl[i] == "Pi"]
    K = [w for w in fam.X if w not in P]
    return hard, cl, xa, xpa, pis, K

def fp2_det(st, Zmask):
    hard, cl, xa, xpa, pis, K = st
    n = len(hard); rows = [0] * n
    for i in hard:
        if cl[i] != "Pi": rows[hard.index(i)] |= 1 << hard.index(i)
    Z = {K[k] for k in range(len(K)) if Zmask >> k & 1}
    if len(Z) % 2:
        for a in pis: rows[a] ^= 1 << a
    for u in K:
        for a, b in (xa.get(u, ()) if u in Z else xpa.get(u, ())):
            rows[a] ^= 1 << b
    return det2(rows, n)

if __name__ == "__main__":
    fn, lim = sys.argv[1], int(sys.argv[2])
    stt = dict(fams=0, P_all=0, fam_someP=0, Ptot=0, Pok=0)
    for ln, line in enumerate(open(fn)):
        if ln >= lim: break
        fam = Fam(json.loads(line)["family"]); seen = set(); oks = []
        for x in fam.X:
            P = frozenset((x, partner_map(fam)[x]))
            if P in seen: continue
            seen.add(P)
            st = fp2_struct(fam, x)
            ok = any(fp2_det(st, z) for z in range(1 << len(st[5])))
            oks.append(ok)
        stt["fams"] += 1; stt["P_all"] += all(oks); stt["fam_someP"] += any(oks); stt["Ptot"] += len(oks); stt["Pok"] += sum(oks)
    print(fn, json.dumps(stt))
