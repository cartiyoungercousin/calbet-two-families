"""Agent H: does Theorem P6 (split T-pair) fire?  P = {p,q} in 𝒯 with every item either T_i = P or
p, q split between S_i and C_i.  Also re-checks the proof's two claims on each firing family:
the T_i = P class has S_i & C_j nonempty (Bollobas), and the split classes stay valid after deletion."""
import os, sys, json
HH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HH, "..", "f"))
from fcommon import *
from collections import Counter


def p6(items):
    Ts = {A & B for A, B in items}
    for P in Ts:
        p, q = elems(P); ok = True
        for A, B in items:
            T = A & B
            if T == P: continue
            S = A & ~T; C = B & ~T
            if not (((S >> p) & 1 and (C >> q) & 1) or ((S >> q) & 1 and (C >> p) & 1)): ok = False; break
        if ok: return P
    return None


def recheck(items, P):
    p, q = elems(P)
    I0 = [(A, B) for A, B in items if A & B == P]
    Ipq = [(A & ~(1 << p), B & ~(1 << q)) for A, B in items if A & B != P and (A >> p) & 1]
    Iqp = [(A & ~(1 << q), B & ~(1 << p)) for A, B in items if A & B != P and (A >> q) & 1]
    bol = all((A1 & ~P) & (B2 & ~P) for x, (A1, _) in enumerate(I0) for y, (_, B2) in enumerate(I0) if x != y)
    return bol and rfam.valid(Fam(Ipq)) and rfam.valid(Fam(Iqp))


if __name__ == "__main__":
    agg = Counter()
    for path in sys.argv[1:]:
        for l in open(path):
            c = json.loads(l)
            if "items" not in c: continue
            it = [(bits(A), bits(B)) for A, B in c["items"]]
            P = p6(it)
            if P is not None: assert recheck(it, P)
            agg[(path.split("/")[-1], P is not None)] += 1
    for k, v in sorted(agg.items()): print(k, v)
