"""Ghost splitting (agent E, Lemma GS in CALBET_E.md).  If x is a non-U point lying in every Y_i,
then Lemma N for the family follows from Lemma N for
   F1 = {(A_i - x, B_i) : x in A_i}   (type (a-1, b))   and   F2 = {(A_i, B_i - x) : x in B_i}  (type (a, b-1)).
This script (1) verifies the block factorisation det M = det M(F1) * det M(F2) numerically at the
special point (phi(x) in rad F), and (2) runs the recursion with terminal cases
   m <= 1;  restricted (|X| = a+b-2);  Theorem U (U <= Y_i for all i),
reporting whether the recursion closes.  Usage: py split.py SET [SET ..]"""
import sys, json, random
from ecommon import *
import rgf, rmat
mul = rgf.mul


def norm(items):
    return [(A, B) for A, B in items]


def sub1(items, x):
    return [(A & ~(1 << x), B) for A, B in items if (A >> x) & 1]


def sub2(items, x):
    return [(A, B & ~(1 << x)) for A, B in items if (B >> x) & 1]


def splitters(items):
    F, X, U, Ts = info(items)
    allY = X
    for A, B in items: allY &= (A | B)
    return elems(allY & ~U)


def closes(items, a, b, depth=0, memo=None):
    """True if the recursion reaches only terminal cases."""
    m = len(items)
    if m <= 1: return True
    F, X, U, Ts = info(items); n = a + b - 2
    assert all(pc(A) == a and pc(B) == b and pc(A & B) == 2 for A, B in items)
    if pc(X) == n: return True
    if all(U & ~(A | B) == 0 for A, B in items): return True
    for x in splitters(items):
        if closes(sub1(items, x), a - 1, b, depth + 1) and closes(sub2(items, x), a, b - 1, depth + 1):
            return True
    return False


def meetdet(items, a, b, phi, Fform):
    n = a + b - 2
    M = rmat.Ctx(Fam(items), a, b, phi).M(Fform)
    return rgf.det(M) if M else 1


def check_factor(items, a, b, x, rng):
    """det M at the special point == det M(F1) * det M(F2) (up to the identification of Lambda^n)."""
    n = a + b - 2; F, X, U, Ts = info(items); N = max(elems(X)) + 1
    phi = {y: [rgf.rnd(rng) for _ in range(n - 1)] + [rgf.rnd(rng)] for y in range(N)}
    phi[x] = [0] * (n - 1) + [1]
    Fform = {(p, q): rgf.rnd(rng) for p in range(n - 1) for q in range(p + 1, n - 1)}
    d = meetdet(items, a, b, phi, Fform)
    phib = {y: v[:n - 1] for y, v in phi.items()}
    s1, s2 = sub1(items, x), sub2(items, x)
    d1 = meetdet(s1, a - 1, b, phib, Fform) if s1 else 1
    d2 = meetdet(s2, a, b - 1, phib, Fform) if s2 else 1
    return d == mul(d1, d2), d != 0


if __name__ == "__main__":
    rng = random.Random(1)
    for s in sys.argv[1:]:
        tot = has = cl = fac = facok = 0
        for name, a, b, items in load(s):
            F, X, U, Ts = info(items)
            if pc(X) == a + b - 2: continue
            tot += 1; sp = splitters(items)
            if sp:
                has += 1
                if fac < 30:
                    ok, nz = check_factor(items, a, b, sp[0], rng); fac += 1; facok += ok
            cl += closes(items, a, b)
        print(s, dict(nonrestricted=tot, has_splitter=has, recursion_closes=cl, factor_checks=fac, factor_ok=facok), flush=True)


# ---------- c-form recursion with B-exchange (Lemma GS-c) ----------
def forbidden(Ts, U):
    def bad(W):
        if W == 0: return True
        if W & (W - 1) == 0: return bool(W & U)
        return W in Ts
    return bad


def exchange_into(items, x):
    """Try to replace each B_j with x notin Y_j by B_j - c + x (c in C_j) keeping validity.
    Exchange principle: the conditions for different j are independent.  Returns new items or None."""
    F, X, U, Ts = info(items); bad = forbidden(Ts, U)
    out = list(items)
    for j, (Aj, Bj) in enumerate(items):
        if ((Aj | Bj) >> x) & 1: continue
        done = False
        for c in elems(Bj & ~Aj):
            Bn = (Bj & ~(1 << c)) | (1 << x)
            if all(i == j or not bad(Ai & Bn) for i, (Ai, _) in enumerate(items)):
                out[j] = (Aj, Bn); done = True; break
        if not done: return None
    return out


def closes_c(items, a, b, memo, stats):
    key = (a, b, frozenset(items))
    if key in memo: return memo[key]
    m = len(items); F, X, U, Ts = info(items); n = a + b - 2
    if m <= 1 or pc(X) == n or all(U & ~(A | B) == 0 for A, B in items):
        memo[key] = True; return True
    res = False
    cov = sorted(elems(X & ~U), key=lambda x: -sum(((A | B) >> x) & 1 for A, B in items))
    for x in cov:
        it2 = exchange_into(items, x)
        if it2 is None: continue
        stats["splits"] = stats.get("splits", 0) + 1
        if closes_c(sub1(it2, x), a - 1, b, memo, stats) and closes_c(sub2(it2, x), a, b - 1, memo, stats):
            res = True; break
    memo[key] = res
    return res


def merge_into(items, x, y):
    """identify y with x (y, x non-U, never in a common Y_i).  Returns new items or None."""
    for A, B in items:
        Y = A | B
        if (Y >> x) & 1 and (Y >> y) & 1: return None
    def mv(S):
        return (S & ~(1 << y)) | (1 << x) if (S >> y) & 1 else S
    return [(mv(A), mv(B)) for A, B in items]


def closes_cm(items, a, b, memo, leaves, use_merge=True):
    """closes_c with merges; collects stuck leaves (families with no admissible splitter)."""
    key = (a, b, frozenset(items))
    if key in memo: return memo[key]
    m = len(items); F, X, U, Ts = info(items); n = a + b - 2
    if m <= 1 or pc(X) == n or all(U & ~(A | B) == 0 for A, B in items):
        memo[key] = True; return True
    N = elems(X & ~U)
    cands = [(x, items) for x in N]
    if use_merge:
        for k, x in enumerate(N):
            for y in N[k + 1:]:
                it = merge_into(items, x, y)
                if it is not None: cands.append((x, it))
    res = False; tried = False
    for x, base in cands:
        it2 = exchange_into(base, x)
        if it2 is None: continue
        tried = True
        if closes_cm(sub1(it2, x), a - 1, b, memo, leaves, use_merge) and closes_cm(sub2(it2, x), a, b - 1, memo, leaves, use_merge):
            res = True; break
    if not tried:
        leaves.append((a, b, items))
    memo[key] = res
    return res


def sub2_direct(items, x):
    """c-form sub-family 2 for a split at the non-U point x WITHOUT requiring x in every Y_j:
    items with x notin A_i; test sets B'_i = B_i - x (x in B_i) or a (b-1)-set found by search
    (x notin Y_i), validity w.r.t. the sub-family's own T-set (exchange principle, per column).
    Returns list or None."""
    J = [(A, B) for A, B in items if not (A >> x) & 1]
    Ts = {A & B for A, B in J}; U = 0
    for t in Ts: U |= t
    bad = forbidden(Ts, U)
    F, X, _, _ = info(items)
    out = []
    for i, (Ai, Bi) in enumerate(J):
        if (Bi >> x) & 1:
            out.append((Ai, Bi & ~(1 << x))); continue
        found = None
        Ci = elems(Bi & ~Ai)
        cands = [Bi & ~(1 << c) for c in Ci]
        others = elems(X & ~(Ai | Bi) & ~(1 << x))
        for k, c in enumerate(Ci):
            for c2 in Ci[k + 1:]:
                for y in others:
                    cands.append((Bi & ~(1 << c) & ~(1 << c2)) | (1 << y))
        for Bn in cands:
            if all(k == i or not bad(Ak & Bn) for k, (Ak, _) in enumerate(J)):
                found = Bn; break
        if found is None: return None
        out.append((Ai, found))
    return out


def closes_d(items, a, b, memo, leaves, use_merge=True):
    key = (a, b, frozenset(items))
    if key in memo: return memo[key]
    m = len(items); F, X, U, Ts = info(items); n = a + b - 2
    if m <= 1 or pc(X) == n or all(U & ~(A | B) == 0 for A, B in items):
        memo[key] = True; return True
    N = elems(X & ~U)
    cands = [(x, items) for x in N]
    if use_merge:
        for k, x in enumerate(N):
            for y in N[k + 1:]:
                it = merge_into(items, x, y)
                if it is not None: cands.append((x, it))
    res = False; tried = False
    for x, base in cands:
        s2 = sub2_direct(base, x)
        if s2 is None: continue
        tried = True
        if closes_d(sub1(base, x), a - 1, b, memo, leaves, use_merge) and closes_d(s2, a, b - 1, memo, leaves, use_merge):
            res = True; break
    if not tried:
        leaves.append((a, b, items))
    memo[key] = res
    return res
