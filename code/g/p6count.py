"""Theorem P6 measurement: does some T-pair P = {p,q} have every item with T_i = P, or p in S_i & q in C_i,
or q in S_i & p in C_i?  Over the U = X, |X| = n+1 sets.  Usage: py p6count.py set ..."""
import sys, json
from collections import Counter
from gcommon import load_set, S, elems


def split_pairs(s):
    out = []
    for P in s.Ts:
        p, q = elems(P); ok = True
        for (A, B), T in zip(s.items, s.T):
            if T == P: continue
            Sm, Cm = A & ~B, B & ~A
            if not (((Sm >> p) & 1 and (Cm >> q) & 1) or ((Sm >> q) & 1 and (Cm >> p) & 1)):
                ok = False; break
        if ok: out.append(elems(P))
    return out

if __name__ == "__main__":
    for which in sys.argv[1:]:
        c = Counter()
        for name, items, a, b in load_set(which):
            s = S(items); pm = len(s.Ts) * 2 == s.N
            c[("PM" if pm else "nonPM", "split" if split_pairs(s) else "none")] += 1
        print(which, json.dumps({f"{k[0]}/{k[1]}": v for k, v in c.items()}))
