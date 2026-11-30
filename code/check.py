"""Independent checker for Calbet's Conjecture (Leader-60 list, Conj. 3.2; BCC30 30.4).

Conditions (original wording): b >= a >= 2, (A_i, B_i)_{i in I}:
  1. |A_i| = a, |B_i| = b, |A_i & B_i| = 2 for all i;
  2. A_i & B_j is NOT a subset of A_k & B_k for all i, j, k in I with i != j
     (k ranges over ALL of I, including k = i and k = j).
Bound: |I| <= f(a,b) = sum_{c=2}^{a} 2^(c-2) * C(a+b-2c, a-c).
Deliberately naive: plain Python sets, O(m^3)."""
from math import comb
import json, sys

def f(a, b):
    return sum(2 ** (c - 2) * comb(a + b - 2 * c, a - c) for c in range(2, a + 1) if a + b - 2 * c >= 0)

def check(fam, a, b, distinct_k_only=False):
    """fam: list of (A, B) with A, B iterables. Returns (ok, reason)."""
    P = [(frozenset(A), frozenset(B)) for A, B in fam]
    for i, (A, B) in enumerate(P):
        if len(A) != a or len(B) != b or len(A & B) != 2:
            return False, f"size condition fails at {i}"
    T = [A & B for A, B in P]
    m = len(P)
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            W = P[i][0] & P[j][1]
            for k in range(m):
                if distinct_k_only and k in (i, j):
                    continue
                if W <= T[k]:
                    return False, f"A_{i} & B_{j} = {sorted(W)} subset of T_{k} = {sorted(T[k])}"
    return True, "ok"

def calbet_example(a, b):
    """The tightness example from the problem statement (ground set {1..a+b-2})."""
    from itertools import combinations, product
    N = a + b - 2
    X = set(range(1, N + 1))
    fam = []
    for c in range(2, a + 1):
        blk = {2 * c - 3, 2 * c - 2}
        earlier = [(2 * d - 3, 2 * d - 2) for d in range(2, c)]
        rest = [x for x in X if x > 2 * c - 2]
        for pick in product(*earlier):
            for R in combinations(rest, a - c):
                A = blk | set(pick) | set(R)
                if len(A) != a:
                    continue
                B = (X - A) | blk
                fam.append((A, B))
    return fam

if __name__ == "__main__":
    if len(sys.argv) > 1:
        d = json.load(open(sys.argv[1]))
        ok, r = check(d["family"], d["a"], d["b"])
        print(sys.argv[1].replace("\\", "/").split("/")[-1], "m =", len(d["family"]), "f =", f(d["a"], d["b"]), ok, r)
    else:
        for a in range(2, 7):
            for b in range(a, 9):
                fam = calbet_example(a, b)
                ok, r = check(fam, a, b)
                print(a, b, "f =", f(a, b), "example size", len(fam), ok, "| trivial C(a+b-2,a-2) =", comb(a + b - 2, a - 2))
