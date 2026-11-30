"""Own random valid-family generators (no agents' code)."""
import random
from itertools import combinations
from r4lib import Fam, valid


def graph_random(U, rng, kind="random"):
    U = list(U)
    rng.shuffle(U)
    if kind == "pm":
        return [frozenset(U[k:k + 2]) for k in range(0, len(U) - 1, 2)]
    E = set()
    # random connected-ish graph covering U
    for k in range(1, len(U)):
        E.add(frozenset((U[k], U[rng.randrange(k)])))
    for _ in range(rng.randrange(0, len(U))):
        u, w = rng.sample(U, 2)
        E.add(frozenset((u, w)))
    return list(E)


def greedy_family(a, b, N, U, Tg, rng, tries=4000, bias=None, mmax=None):
    """greedy random valid family on [N] whose T's lie in Tg (a graph on U).  Validity is
    checked against the down-set of Tg (stronger than the family's own), then literally.
    bias: optional function rng -> (A,B) proposal."""
    X = list(range(N))
    Uset = set(U)
    Tset = set(Tg)

    def badW(W):
        return len(W) == 0 or (len(W) == 1 and W <= Uset) or W in Tset

    items = []
    for _ in range(tries):
        if bias is not None and rng.random() < 0.5:
            it = bias(rng)
            if it is None:
                continue
            A, B = it
        else:
            T = rng.choice(Tg)
            rest = [x for x in X if x not in T]
            rng.shuffle(rest)
            S = rest[:a - 2]
            Cc = rest[a - 2:a - 2 + b - 2]
            A = frozenset(T) | frozenset(S)
            B = frozenset(T) | frozenset(Cc)
        if len(A & B) != 2 or (A & B) not in Tset:
            continue
        if (A, B) in items:
            continue
        ok = True
        for (A2, B2) in items:
            if badW(A & B2) or badW(A2 & B):
                ok = False
                break
        if ok:
            items.append((A, B))
            if mmax and len(items) >= mmax:
                break
    if not items:
        return None
    fam = Fam(items)
    if fam.a != a:
        return None
    assert valid(fam)
    return fam
