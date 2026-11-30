"""Agent F: bound-level splitter recursion with exchange moves ("potential splitters").

For a non-U point x and an item j with x notin Y_j, an A-move replaces A_j by T_j + x + R (R disjoint
from B_j, |R| = a-3) and a B-move replaces B_j by T_j + x + R (R disjoint from A_j, |R| = b-3).
Validity of a move is checked against every ORIGINAL item i != j not containing x on the other side
(items that already contain x on the other side, or receive it by a move, meet the new set in x,
which is a non-U point, hence are automatically fine).  So moves for different j are independent,
and if every j in I_0(x) has a move, x becomes a splitter of a valid family of the same size and type.
"""
import sys, json, time
from itertools import combinations
from fcommon import *


def moves_for(items, x, j, a, b, bad, first=True):
    """list of ('A'|'B', newset) moves putting x into Y_j."""
    X = X_of(items)
    A, B = items[j]
    T = A & B
    out = []
    # A-move
    others = [Bi for i, (Ai, Bi) in enumerate(items) if i != j and not (Bi >> x) & 1]
    pool = elems(X & ~B & ~(1 << x))
    k = a - 3
    if k <= len(pool):
        for R in combinations(pool, k):
            An = T | (1 << x) | bits(R)
            if all(not bad(An & Bi) for Bi in others):
                out.append(('A', An))
                if first:
                    return out
    otherA = [Ai for i, (Ai, Bi) in enumerate(items) if i != j and not (Ai >> x) & 1]
    pool = elems(X & ~A & ~(1 << x))
    k = b - 3
    if k <= len(pool):
        for R in combinations(pool, k):
            Bn = T | (1 << x) | bits(R)
            if all(not bad(Ai & Bn) for Ai in otherA):
                out.append(('B', Bn))
                if first:
                    return out
    return out


def potential(items, a, b):
    """return (x, new_items) for the first non-U x that can be made a splitter, else None."""
    U = U_of(items); X = X_of(items)
    bad = badfn(items)
    for x in elems(X & ~U):
        I0 = [j for j, (A, B) in enumerate(items) if not ((A | B) >> x) & 1]
        new = list(items)
        ok = True
        for j in I0:
            mv = moves_for(items, x, j, a, b, bad)
            if not mv:
                ok = False
                break
            side, S = mv[0]
            new[j] = (S, items[j][1]) if side == 'A' else (items[j][0], S)
        if ok:
            return x, new
    return None


def sub1(items, x):
    return [(A & ~(1 << x), B) for A, B in items if (A >> x) & 1]


def sub2(items, x):
    return [(A, B & ~(1 << x)) for A, B in items if (B >> x) & 1]


class Stats:
    def __init__(self):
        self.nodes = 0; self.direct = 0; self.via_move = 0; self.stuck = []


def reduce_(items, a, b, st, check=True, depth=0):
    items, a, b = norm_type(items, a, b)
    st.nodes += 1
    m = len(items)
    if m <= 1 or a <= 4:
        return
    n = a + b - 2
    if pc(X_of(items)) <= n:
        return
    if check:
        assert valid(items), "invalid family produced"
        assert all(pc(A) == a and pc(B) == b and pc(A & B) == 2 for A, B in items)
    sp = splitters(items)
    if sp:
        st.direct += 1
        x = sp[0]; new = items
    else:
        r = potential(items, a, b)
        if r is None:
            st.stuck.append((a, b, items))
            return
        st.via_move += 1
        x, new = r
        if check:
            assert valid(new) and x in splitters(new)
    reduce_(sub1(new, x), a - 1, b, st, check, depth + 1)
    reduce_(sub2(new, x), a, b - 1, st, check, depth + 1)


def describe(a, b, items):
    X = X_of(items); U = U_of(items)
    return dict(a=a, b=b, m=len(items), X=pc(X), U=pc(U), nonU=pc(X & ~U), f=f_bound(a, b))


if __name__ == "__main__":
    out = open(sys.argv[1], "w")
    for s in sys.argv[2:]:
        fams = load_any(s)
        tot = sf = closed = 0
        t0 = time.time()
        for name, a, b, items in fams:
            items, a, b = norm_type(items, a, b)
            st = Stats()
            reduce_(items, a, b, st)
            top_sf = (not splitters(items)) and pc(X_of(items)) > a + b - 2
            tot += 1; sf += top_sf; closed += (not st.stuck)
            rec = dict(name=name, **describe(a, b, items), splitter_free=top_sf, nodes=st.nodes,
                       direct=st.direct, via_move=st.via_move, stuck=[describe(*t) for t in st.stuck])
            out.write(json.dumps(rec) + "\n")
        print(s, dict(families=tot, top_splitter_free_nonrestricted=sf, recursion_reaches_only_a4_or_restricted=closed,
                      secs=round(time.time() - t0, 1)), flush=True)
