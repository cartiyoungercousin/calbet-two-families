"""Agent F: B(n,k,d) = rank of (omega ^ : Lambda^k -> Lambda^{k+2}) on GF(2)^n for omega of rank d
(= rank of iota_F : Lambda^{k+2} -> Lambda^k, the bound a certificate of rank d gives, k = a-2).
Exact over GF(2) (rank is GL-invariant and the canonical omega is defined over GF(2))."""
import sys, json
from itertools import combinations
sys.path.insert(0, "../c")
from fcommon import g_alt, f_bound


def rank_gf2(rows):
    piv = {}; r = 0
    for v in rows:
        while v:
            h = v.bit_length() - 1
            if h in piv: v ^= piv[h]
            else: piv[h] = v; r += 1; break
    return r


def B(n, k, d):
    tgt = {S: t for t, S in enumerate(combinations(range(n), k + 2))}
    rows = []
    for S in combinations(range(n), k):
        v = 0; s = set(S)
        for t in range(d // 2):
            P = {2 * t, 2 * t + 1}
            if P & s: continue
            v ^= 1 << tgt[tuple(sorted(s | P))]
        rows.append(v)
    return rank_gf2(rows)


if __name__ == "__main__":
    tab = {}
    for a in range(3, 8):
        for b in range(a, 9):
            n = a + b - 2
            if n > 12: continue
            row = {d: B(n, a - 2, d) for d in range(2, n + 1, 2)}
            tab[f"{a},{b}"] = row
            print(a, b, "f =", f_bound(a, b), "B by d:", row, flush=True)
    json.dump(tab, open("logs/lowrankB.json", "w"))
