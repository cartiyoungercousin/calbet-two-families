"""Replay a push-out chain step with referee-4 objects only: literal validity, distinct items,
ground set, U, T-graph, and the O1 hypothesis (K = X - x, x not in U: no vertex has both an in- and an
out-arc of D_K) plus a generic det M != 0 for the reduced family and the original."""
import sys, json, random
from r5lib import *
from r4lib import generic_phiF
rng = random.Random(3)
cores = {}
for tag, nm, fam in load_cores():
    cores.setdefault(tag, fam)
tag, y, prefix = sys.argv[1], int(sys.argv[2]), json.loads(sys.argv[3])
fam = cores[tag]
order = prefix + [u for u in fam.X if u != y and u not in prefix]
def push(S):
    if y not in S: return S
    t = next(t for t in order if t not in S)
    assert t in prefix, "prefix does not determine the push"
    return (S - {y}) | {t}
new = [(push(A), push(B)) for A, B in fam.items]
nf = Fam(new)
print("orig: m", fam.m, "|X|", fam.N, "n", fam.n, "|U|", len(fam.U), "valid", valid(fam))
print("pushed: distinct", len(set(new)) == len(new), "valid", valid(nf), "|X|", nf.N, "|U|", len(nf.U),
      "U==X", nf.U == set(nf.X), "T-graph degrees", sorted(set(sum(1 for t in nf.Tset if u in t) for u in nf.U)))
if nf.N == nf.n + 1 and nf.U != set(nf.X):
    x = sorted(set(nf.X) - nf.U)[0]
    ins = set(j for i in range(nf.m) for j in range(nf.m) if i != j and x in nf.W(i, j))
    outs = set(i for i in range(nf.m) for j in range(nf.m) if i != j and x in nf.W(i, j))
    print("O1 point", x, "items with both in- and out-arc:", len(ins & outs))
for F_ in (fam, nf):
    phi, F = generic_phiF(F_, rng)
    print("generic det M != 0:", det(meet_literal(F_, phi, F)) != 0)
