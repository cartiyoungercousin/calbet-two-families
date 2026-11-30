"""Agent K: PM-case model library.

Ground set X = {0..N-1}, N = a+b-1 = n+1 (a+b odd), fixed perfect matching PM = {2k,2k+1}.
Item = (A,B), |A|=a, |B|=b, A∩B = T in PM, |A∪B| = n (misses one point r).
STRONG conflict (= validity when all PM edges occur as T's): for i != j need
|A_i∩B_j| >= 2 and A_i∩B_j not a PM edge (singletons/empty always lie in some T since PM covers X).
"""
from itertools import combinations
from math import comb


def f_ab(a, b):
    a, b = min(a, b), max(a, b)  # max is symmetric under (A,B)->(B,A)
    return sum(2 ** (c - 2) * comb(a + b - 2 * c, a - c) for c in range(2, a + 1))


def pm(N):
    return [frozenset((2 * k, 2 * k + 1)) for k in range(N // 2)]


def items(a, b):
    N = a + b - 1
    PM = pm(N)
    out = []
    for ti, T in enumerate(PM):
        for r in range(N):
            if r in T:
                continue
            rest = [x for x in range(N) if x not in T and x != r]
            for S in combinations(rest, a - 2):
                C = [x for x in rest if x not in S]
                A = frozenset(T) | frozenset(S)
                B = frozenset(T) | frozenset(C)
                out.append((A, B, ti, r))
    return out


def bad(A, B, PMset):
    W = A & B
    return len(W) < 2 or W in PMset


def conflicts(a, b, its=None):
    N = a + b - 1
    PMset = set(pm(N))
    its = its or items(a, b)
    m = len(its)
    E = []
    for i in range(m):
        Ai, Bi = its[i][0], its[i][1]
        for j in range(i + 1, m):
            Aj, Bj = its[j][0], its[j][1]
            if bad(Ai, Bj, PMset) or bad(Aj, Bi, PMset):
                E.append((i, j))
    return E


def valid_literal(fam):
    """Literal validity: |A|,|B| fixed per family, |T|=2, A_i∩B_j ⊄ T_k for all i!=j, all k."""
    Ts = [A & B for A, B in fam]
    if any(len(T) != 2 for T in Ts):
        return False
    for i, (Ai, Bi) in enumerate(fam):
        for j, (Aj, Bj) in enumerate(fam):
            if i == j:
                continue
            W = Ai & Bj
            if any(W <= T for T in Ts):
                return False
    return True
