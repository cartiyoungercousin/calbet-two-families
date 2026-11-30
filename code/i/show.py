"""Print a saturated family: items as (T, S, C, r), labels with multiplicities."""
import sys
from icommon import *
fams = load_sat()
idx = int(sys.argv[1])
name, items, a, b = fams[idx]
s = S(items)
print(name, "a,b", a, b, "m", s.m, "N", s.N, "R", s.R)
pmap = partner_map(s)
print("pairs", sorted(tuple(elems(T)) for T in s.Ts))
for i, (A, B) in enumerate(items):
    T = A & B
    print(i, "T", elems(T), "S", elems(A & ~T), "C", elems(B & ~T), "r", s.r[i])
for e in nonT_pairs(s):
    print(elems(e), [(i, j, s.arcs[(i, j)][1]) for i, j in s.lab[e]])
