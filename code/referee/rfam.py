"""Referee: set-pair families as bitmasks, validity, bound, generators (independent code)."""
import random
from itertools import combinations
from math import comb


def f_bound(a, b):
    return sum(2 ** (c - 2) * comb(a + b - 2 * c, a - c) for c in range(2, a + 1))


def g_alt(n, k):
    return sum((-1) ** j * comb(n, k - 2 * j) for j in range(0, k // 2 + 1))


def pc(x):
    return bin(x).count("1")


def bits(xs):
    m = 0
    for x in xs:
        m |= 1 << x
    return m


def elems(m):
    out = []
    i = 0
    while m:
        if m & 1:
            out.append(i)
        m >>= 1
        i += 1
    return out


class Fam:
    """items: list of (A, B) bitmasks."""

    def __init__(self, items):
        self.items = list(items)

    @property
    def m(self):
        return len(self.items)

    def T(self, i):
        A, B = self.items[i]
        return A & B

    def Tset(self):
        return {A & B for A, B in self.items}

    def U(self):
        u = 0
        for A, B in self.items:
            u |= A & B
        return u

    def X(self):
        x = 0
        for A, B in self.items:
            x |= A | B
        return x


def shape_ok(fam, a, b):
    return all(pc(A) == a and pc(B) == b and pc(A & B) == 2 for A, B in fam.items)


def valid(fam, distinct_k_only=False):
    """condition 2: A_i & B_j not a subset of T_k, all i != j and ALL k (or k not in {i,j})."""
    Ts = [A & B for A, B in fam.items]
    m = len(Ts)
    for i in range(m):
        Ai = fam.items[i][0]
        for j in range(m):
            if i == j:
                continue
            x = Ai & fam.items[j][1]
            for k in range(m):
                if distinct_k_only and k in (i, j):
                    continue
                if x & ~Ts[k] == 0:
                    return False
    return True


def forbidden_test(Ts_set, U):
    """x is forbidden iff x is in the down-set of T: empty, a U-point, or a T-pair."""
    def bad(x):
        if x == 0:
            return True
        if x & (x - 1) == 0:
            return bool(x & U)
        return x in Ts_set
    return bad


def can_add(fam_items, Ts_set, U, item):
    A, B = item
    T = A & B
    Ts2 = Ts_set | {T}
    U2 = U | T
    bad = forbidden_test(Ts2, U2)
    if T in Ts_set:
        pass
    for (Ai, Bi) in fam_items:
        if bad(A & Bi) or bad(Ai & B):
            return False
    if T not in Ts_set:
        # new T may newly forbid old cross intersections
        for i, (Ai, Bi) in enumerate(fam_items):
            for j, (Aj, Bj) in enumerate(fam_items):
                if i != j and (Ai & Bj) & ~T == 0:
                    return False
    return True


def tight_example(a, b):
    """The source's construction on {1..a+b-2} (shifted to 0-based)."""
    n = a + b - 2
    ground = list(range(1, n + 1))
    items = []
    for c in range(2, a + 1):
        Tc = {2 * c - 3, 2 * c - 2}
        for A in combinations(ground, a):
            A = set(A)
            if not Tc <= A:
                continue
            if all(len(A & {2 * d - 3, 2 * d - 2}) == 1 for d in range(2, c)):
                B = (set(ground) - A) | Tc
                items.append((bits(x - 1 for x in A), bits(x - 1 for x in B)))
    return Fam(items)


def random_item(rng, a, b, N):
    Y = rng.sample(range(N), a + b - 2)
    T = Y[:2]
    S = Y[2:a]
    C = Y[a:]
    return (bits(T + S), bits(T + C))


def greedy(rng, a, b, N, start=None, tries=20000, bias_new=None):
    items = list(start.items) if start else []
    Ts = {A & B for A, B in items}
    U = 0
    for t in Ts:
        U |= t
    seen = set(items)
    for _ in range(tries):
        it = random_item(rng, a, b, N)
        if bias_new is not None:
            # force use of at least one point >= bias_new
            if (it[0] | it[1]) >> bias_new == 0:
                continue
        if it in seen:
            continue
        if can_add(items, Ts, U, it):
            items.append(it)
            seen.add(it)
            Ts.add(it[0] & it[1])
            U |= it[0] & it[1]
    return Fam(items)


def perturbed_extremal(rng, a, b, N, r):
    """extremal example on [n] minus r items, then greedily add items whose Y contains a new point >= n."""
    base = tight_example(a, b)
    n = a + b - 2
    r = min(r, base.m - 1)
    items = rng.sample(base.items, base.m - r)
    Ts = {A & B for A, B in items}
    U = 0
    for t in Ts:
        U |= t
    for _ in range(20000):
        new = rng.randrange(n, N)
        Y = [new] + rng.sample([x for x in range(N) if x != new], n - 1)
        rng.shuffle(Y)
        T, S, C = Y[:2], Y[2:a], Y[a:]
        it = (bits(T + S), bits(T + C))
        if it not in items and can_add(items, Ts, U, it):
            items.append(it)
            Ts.add(it[0] & it[1])
            U |= it[0] & it[1]
    return Fam(items)


def valid_fast(fam):
    """O(m^2) form: A_i & B_j must avoid the down-set {empty, U-points, T-pairs}."""
    Ts = fam.Tset()
    bad = forbidden_test(Ts, fam.U())
    its = fam.items
    for i, (Ai, _) in enumerate(its):
        for j, (_, Bj) in enumerate(its):
            if i != j and bad(Ai & Bj):
                return False
    return True


def is_valid(fam):
    v = valid_fast(fam)
    if fam.m <= 70:
        assert v == valid(fam), "validity forms disagree"
    return v
