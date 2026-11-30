"""Agent E: Proposition 4 with a per-arc choice of side (Proposition E2 in CALBET_E.md).
For a backward arc (i,j) (j before i, |A_i & B_j| <= 2) it suffices that omega(phibar R) = 0 either
for all pairs R with W <= R <= A_i (A-side, the original (c)) or for all pairs R with W <= R <= B_j
(B-side; the meet phi(A_i) v phi(B_j) also expands over the 2-subsets of B_j).
The end-to-end check (referee rmat.Ctx, A-side expansion of the same M) is independent of the side.
Solver: order (heuristic / random), side per singleton arc (A, B, or by a load rule), ghosts, d,
generic sequential placement (as in agent D's tri.py)."""
import time, random
from itertools import combinations
import sys, os
from ecommon import *
import tri  # agent D: omega, nullspace, Jvec, end_to_end, heuristic_order

arcs_of = tri.arcs_of


def zero_pairs_sided(items, order, side):
    """side(i, j) -> 'A' or 'B' for singleton backward arcs.  Returns Z (pair bitmasks) and the
    singleton points of backward arcs."""
    pos = {i: t for t, i in enumerate(order)}
    Z = set(); singles = set()
    for i, j in arcs_of(items):
        if pos[j] > pos[i]:
            continue
        W = items[i][0] & items[j][1]
        if pc(W) == 2:
            Z.add(W); continue
        y = elems(W)[0]; singles.add(y)
        S = items[i][0] if side(i, j) == 'A' else items[j][1]
        for q in elems(S & ~W):
            Z.add(W | (1 << q))
    return Z, singles


def solve(items, a, b, rng, budget_s=20.0, sides=("A", "B", "min", "rand")):
    n = a + b - 2; F, X, U, Ts = info(items)
    Xl = elems(X); nonU = [x for x in Xl if not (U >> x) & 1]
    m = len(items); t0 = time.time(); tries = 0; k = 0
    while time.time() - t0 < budget_s:
        k += 1
        order = tri.heuristic_order(items, U, rng, noise=0 if k == 1 else rng.choice([0.5, 2, 5, 20])) \
            if k % 2 else rng.sample(range(m), m)
        for sd in sides:
            if sd in ("A", "B"):
                side = lambda i, j, s=sd: s
            elif sd == "rand":
                cache = {}
                def side(i, j, cache=cache):
                    if (i, j) not in cache: cache[(i, j)] = rng.choice("AB")
                    return cache[(i, j)]
            else:  # 'min': side whose set has fewer U-points (fewer conflicts with T-pairs)
                side = lambda i, j: 'A' if pc(items[i][0] & U) <= pc(items[j][1] & U) else 'B'
            Z, singles = zero_pairs_sided(items, order, side)
            if any(Q in Z for Q in Ts):
                continue
            forced = set(y for y in singles if not (U >> y) & 1)
            for ghosts in (set(), forced, forced | set(y for y in nonU if rng.random() < 0.3)):
                for d in range(n - n % 2, 1, -2):
                    tries += 1
                    porder = list(Xl); rng.shuffle(porder)
                    if rng.random() < 0.5:
                        porder.sort(key=lambda p: 0 if (U >> p) & 1 else 1)
                    phib = tri.place(items, U, Z, ghosts, d, rng, porder)
                    if phib is None:
                        continue
                    trio, nz, diag = tri.end_to_end(items, a, b, order, phib, d, rng)
                    return dict(ok=bool(trio and nz), end_to_end_tri=trio, end_to_end_det=nz, diagonal=diag,
                                d=d, side=sd, ghosts=sorted(ghosts), order=order, tries=tries,
                                sec=round(time.time() - t0, 2))
    return dict(ok=False, tries=tries, sec=round(time.time() - t0, 2))
