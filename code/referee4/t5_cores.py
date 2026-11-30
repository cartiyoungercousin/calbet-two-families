"""Item 3: 'all 245 distinct excess cores close by proved criteria'.
For each distinct core (own code, data files only):
  - literal validity; generic det M != 0 (literal (G3) at a random point: itself an exact
    per-family proof of Lemma N, hence m <= f);
  - Theorem O' (whole family): some n-set K with condition (a) and D_K acyclic;
  - Theorem O' on SCC blocks of the possible support {|A_i & B_j| <= 2};
  - P6 (split T-pair), with literal re-check of the classes;
  - for the rest: listed for MD_2 / J4 (t6).
Every O' certificate is also confirmed by det N_K != 0 at a random point."""
import random, json, sys, time
from itertools import combinations
from r4lib import *

rng = random.Random(55)


def condition_a(fam, items_idx, K):
    Kset = set(K)
    TK = [fam.T[i] for i in items_idx if fam.T[i] <= Kset]
    UK = set()
    for P in TK:
        UK |= P
    for i in items_idx:
        t = fam.T[i]
        inter = t & Kset
        if len(inter) == 2:
            continue
        if len(inter) == 0 and TK:
            continue
        if len(inter) == 1 and inter <= UK:
            continue
        return False
    return True


def DK_acyclic(fam, items_idx, K):
    Kset = set(K)
    arcs = {i: [] for i in items_idx}
    for i in items_idx:
        for j in items_idx:
            if i != j:
                W = fam.W(i, j)
                if len(W) <= 2 and (W - Kset):
                    arcs[i].append(j)
    return acyclic(items_idx, arcs)


def find_Oprime(fam, items_idx):
    for K in combinations(fam.X, fam.n):
        if condition_a(fam, items_idx, K) and DK_acyclic(fam, items_idx, K):
            return frozenset(K)
    return None


def NK_sub_det(fam, items_idx, K):
    sub = Fam([fam.items[i] for i in items_idx])
    # keep the full ground set: phi on all of X
    Ks = sorted(K)
    idx = {k: r for r, k in enumerate(Ks)}
    n = fam.n
    phi = {}
    for x in fam.X:
        if x in idx:
            v = [0] * n; v[idx[x]] = 1
        else:
            v = [rnd(rng) for _ in range(n)]
        phi[x] = v
    TK = set(fam.T[i] for i in items_idx if fam.T[i] <= set(K))
    F = [[0] * n for _ in range(n)]
    for P in TK:
        u, w = sorted(P)
        g = rnd(rng)
        F[idx[u]][idx[w]] = F[idx[w]][idx[u]] = g
    sub.X = fam.X
    return det(meet_literal(sub, phi, F))


def p6_check(fam):
    """split T-pair P = {p,q}: every item has T_i = P, or p in S_i & q in C_i, or q in S_i & p in C_i.
    Re-check: I_P is a Bollobas system (S_i, C_i); I_pq, I_qp give valid (a-1,b-1) families."""
    for P in fam.Tset:
        p, q = sorted(P)
        IP, Ipq, Iqp = [], [], []
        ok = True
        for i in range(fam.m):
            if fam.T[i] == P:
                IP.append(i)
            elif p in fam.S[i] and q in fam.C[i]:
                Ipq.append(i)
            elif q in fam.S[i] and p in fam.C[i]:
                Iqp.append(i)
            else:
                ok = False
                break
        if not ok:
            continue
        # Bollobas
        for i in IP:
            for j in IP:
                if (fam.S[i] & fam.C[j]) == set() and i != j:
                    return ("P6-bollobas-broken", P)
                if i == j and fam.S[i] & fam.C[i]:
                    return ("P6-bollobas-broken", P)
        parts = []
        for cls, (dp, dq) in ((Ipq, (p, q)), (Iqp, (q, p))):
            if not cls:
                parts.append((0, None))
                continue
            sub = Fam([(fam.items[i][0] - {dp}, fam.items[i][1] - {dq}) for i in cls])
            if not valid(sub) or sub.a != fam.a - 1 or sub.b != fam.b - 1:
                return ("P6-class-invalid", P)
            parts.append((len(cls), (sub.a, sub.b)))
        return ("P6", sorted(P), len(IP), parts)
    return None


if __name__ == "__main__":
    t0 = time.time()
    seen = {}
    for tag, nm, fam in load_cores():
        c = canon(fam)
        if c not in seen:
            seen[c] = (tag, nm, fam)
    print("distinct cores", len(seen))
    summ = {}
    rest = []
    out = open("logs/t5_cores.jsonl", "w")
    for c, (tag, nm, fam) in seen.items():
        rec = {"tag": tag, "a": fam.a, "b": fam.b, "m": fam.m, "e": fam.N - fam.n, "U": len(fam.U)}
        assert valid(fam)
        rec["m_le_f"] = fam.m <= f_ab(fam.a, fam.b)
        # generic det
        nz = False
        for _ in range(3):
            phi, F = generic_phiF(fam, rng)
            if det(meet_literal(fam, phi, F)):
                nz = True
                break
        rec["generic_det_nonzero"] = nz
        all_idx = list(range(fam.m))
        K = find_Oprime(fam, all_idx)
        how = None
        if K is not None:
            d = NK_sub_det(fam, all_idx, K) or NK_sub_det(fam, all_idx, K)
            rec["Oprime_K"] = sorted(K)
            rec["Oprime_det_nonzero"] = bool(d)
            how = "O'(whole)"
        else:
            # SCC blocks of possible support |W| <= 2
            arcs = {i: [j for j in all_idx if j != i and len(fam.W(i, j)) <= 2] for i in all_idx}
            blocks = sccs(all_idx, arcs)
            ok = True
            bK = []
            for bl in blocks:
                if len(bl) == 1:
                    continue
                Kb = find_Oprime(fam, bl)
                if Kb is None:
                    ok = False
                    break
                if not (NK_sub_det(fam, bl, Kb) or NK_sub_det(fam, bl, Kb)):
                    ok = False
                    rec["block_det_zero"] = True
                    break
                bK.append((bl, sorted(Kb)))
            if ok:
                how = "O'(SCC blocks)"
                rec["blocks"] = [len(b) for b, _ in bK]
            else:
                r = p6_check(fam)
                if r is not None and r[0] == "P6":
                    how = "P6"
                    rec["P6"] = r
                elif r is not None:
                    how = r[0]
                else:
                    how = "rest"
                    rest.append(tag)
        rec["how"] = how
        summ[(tag[:2], how)] = summ.get((tag[:2], how), 0) + 1
        out.write(json.dumps(rec) + "\n")
    out.close()
    for k, v in sorted(summ.items()):
        print(k, v)
    L = [json.loads(l) for l in open("logs/t5_cores.jsonl")]
    print("generic det != 0:", sum(r["generic_det_nonzero"] for r in L), "/", len(L))
    print("m <= f:", sum(r["m_le_f"] for r in L), "/", len(L))
    print("O' certificates with det N_K != 0:", sum(r.get("Oprime_det_nonzero", False) for r in L),
          "/", sum("Oprime_K" in r for r in L))
    print("P6 firings:", [(r["tag"], r["P6"]) for r in L if r["how"] == "P6"])
    print("rest:", rest)
    print("secs %.0f" % (time.time() - t0))
