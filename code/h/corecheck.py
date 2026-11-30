"""Agent H: top-level core test (F's definition) for a family, plus literal validity."""
import os, sys, json
HH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HH, "..", "f"))
from fcommon import *
from shrinkx import solve_exact
from xsplit import potential
from reduce import cooccur


def is_core(items, a, b):
    items, a, b = norm_type(items, a, b)
    n = a + b - 2; X = X_of(items); U = U_of(items)
    why = []
    if not rfam.valid(Fam(items)): return False, ["INVALID"]
    if a <= 4: why.append("a<=4")
    if pc(X) <= n: why.append("R")
    if pc(X) == n + 1 and X & ~U: why.append("O1")
    if all(U & ~(A | B) == 0 for A, B in items): why.append("U")
    N = elems(X & ~U)
    if any(not cooccur(items, x, y) for i, x in enumerate(N) for y in N[i + 1:]): why.append("merge")
    if splitters(items): why.append("split")
    if solve_exact(items) is not None: why.append("shrink")
    if potential(items, a, b) is not None: why.append("XS")
    return (not why), why


if __name__ == "__main__":
    for l in open(sys.argv[1]):
        r = json.loads(l)
        it = [(bits(A), bits(B)) for A, B in r["items"]]
        ok, why = is_core(it, r["a"], r["b"])
        print(r["name"][-45:], r["a"], r["b"], "m", r["m"], "X", r["X"], "core" if ok else why)
