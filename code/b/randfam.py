r"""Random maximal (greedy) valid families on [N] (bitmask implementation), used to stress-test
structural claims.  An item is (S, T, C) with |S| = a-2, |T| = 2, |C| = b-2, pairwise disjoint.
valid(F): for i != j, W = A_i & B_j is not a subset of any T_k."""
import random, itertools

def pc(x): return bin(x).count('1')

def rand_item(a, b, N, rng, core=None):
    pts = list(range(N)); rng.shuffle(pts)
    T = pts[:2]; S = pts[2:a]; C = pts[a:a + b - 2]
    m = lambda L: sum(1 << p for p in L)
    return (m(S), m(T), m(C))

class Fam:
    def __init__(self): self.items = []; self.Ts = {}; self.U = {}; self.small = {}  # W -> count

    def _bad(self, W, extraT=None):
        if W == 0: return True
        if pc(W) == 1: return self.U.get(W, 0) > 0 or (extraT is not None and W & extraT == W)
        if pc(W) == 2: return self.Ts.get(W, 0) > 0 or (extraT is not None and W == extraT)
        return False

    def can_add(self, it):
        S, T, C = it; A, B = S | T, C | T
        if self.Ts.get(T) is not None or True:
            # existing small W's that would be covered by T
            for W, cnt in self.small.items():
                if cnt and (W & T) == W: return False
        for (S2, T2, C2) in self.items:
            A2, B2 = S2 | T2, C2 | T2
            for W in (A & B2, A2 & B):
                if pc(W) <= 2 and self._bad(W, T): return False
        return True

    def add(self, it):
        S, T, C = it; A, B = S | T, C | T
        for (S2, T2, C2) in self.items:
            A2, B2 = S2 | T2, C2 | T2
            for W in (A & B2, A2 & B):
                if pc(W) <= 2: self.small[W] = self.small.get(W, 0) + 1
        self.items.append(it); self.Ts[T] = self.Ts.get(T, 0) + 1
        for p in range(T.bit_length()):
            if T >> p & 1: self.U[1 << p] = self.U.get(1 << p, 0) + 1

def greedy(a, b, N, rng, tries=20000, cands=None):
    F = Fam(); fails = 0
    pool = cands
    while fails < tries:
        it = rng.choice(pool) if pool else rand_item(a, b, N, rng)
        if it in F.items or not F.can_add(it): fails += 1; continue
        F.add(it); fails = 0
    return F.items

def to_sets(items, N):
    out = []
    for S, T, C in items:
        A = [p for p in range(N) if (S | T) >> p & 1]; B = [p for p in range(N) if (C | T) >> p & 1]
        out.append((A, B))
    return out

def all_items(a, b, N):
    out = []
    for T in itertools.combinations(range(N), 2):
        r = [x for x in range(N) if x not in T]
        for S in itertools.combinations(r, a - 2):
            r2 = [x for x in r if x not in S]
            for C in itertools.combinations(r2, b - 2):
                out.append((sum(1 << p for p in S), sum(1 << p for p in T), sum(1 << p for p in C)))
    return out
