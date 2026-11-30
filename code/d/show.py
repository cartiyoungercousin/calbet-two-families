"""Print a family as (S | T | C) with K = U, outside types, the arc digraph and cross intersections."""
import sys
from common import *
fams = {f[0]: f for f in load_all()}
for key in sys.argv[1:]:
    name, a, b, items = fams[key]
    fam = Fam(items); U = fam.U(); X = fam.X(); n = a + b - 2
    print("==", name, "a,b", a, b, "m", len(items), "U", elems(U), "O", elems(X & ~U))
    for i, (A, B) in enumerate(items):
        print(" ", i, elems(A & ~B), elems(A & B), elems(B & ~A), " K-minus-Y:", elems(U & ~(A | B)))
    for i in range(len(items)):
        for j in range(len(items)):
            W = items[i][0] & items[j][1]
            if i != j and pc(W) <= 2 and (W & ~U):
                print("   arc", i, "->", j, "W", elems(W))
