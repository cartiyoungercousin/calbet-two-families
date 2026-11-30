"""Own exhaustive enumerator of valid families on [N] (items (A, B), |A| = a, |B| = b, |A & B| = 2).
enum_families(a, b, N, item_filter, first, cap_secs) yields every valid family (as index lists) that contains
item `first` and whose other items have larger index, with the literal condition checked incrementally:
for i != j in the family, A_i & B_j is not a subset of any T_k in the family."""
import time
from itertools import combinations
from r3lib import pc, el, bm


def all_items(a, b, N, keep=None):
    pts = list(range(N)); out = []
    for T in combinations(pts, 2):
        rest = [p for p in pts if p not in T]
        for S in combinations(rest, a - 2):
            rest2 = [p for p in rest if p not in S]
            for Cc in combinations(rest2, b - 2):
                A = bm(T + S); B = bm(T + Cc)
                if keep is None or keep(A, B):
                    out.append((A, B))
    return out


def enum_families(items, first=0, maxsize=None, cap_secs=60, min_extra=None):
    m = len(items)
    T = [A & B for A, B in items]
    # pairwise data: W[i][j] = A_i & B_j
    W = [[items[i][0] & items[j][1] for j in range(m)] for i in range(m)]
    def sub_T(w, Tset, Umask):
        c = pc(w)
        if c == 0:
            return True
        if c == 1:
            return bool(w & Umask)
        if c == 2:
            return w in Tset
        return False
    # pairwise compatibility on their own
    def pc_ok(i, j):
        Ts = {T[i], T[j]}; Um = T[i] | T[j]
        return not sub_T(W[i][j], Ts, Um) and not sub_T(W[j][i], Ts, Um)
    compat = [set() for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            if pc_ok(i, j):
                compat[i].add(j); compat[j].add(i)
    t0 = time.time()
    state = {"timeout": False, "count": 0}
    fam = [first]
    smallW = [W[first][first]] if False else []
    def rec(cands, Tset, Um, smalls):
        state["count"] += 1
        yield list(fam)
        if maxsize is not None and len(fam) >= maxsize:
            return
        if time.time() - t0 > cap_secs:
            state["timeout"] = True
            return
        for idx, c in enumerate(cands):
            Tc = T[c]
            nT = Tset | {Tc}; nU = Um | Tc
            # old small intersections against the new T
            if any(sub_T(w, nT, nU) for w in smalls):
                continue
            new_smalls = []
            okc = True
            for j in fam:
                for w in (W[c][j], W[j][c]):
                    if pc(w) <= 2:
                        if sub_T(w, nT, nU):
                            okc = False; break
                        new_smalls.append(w)
                if not okc:
                    break
            if not okc:
                continue
            fam.append(c)
            nc = [d for d in cands[idx + 1:] if d in compat[c]]
            yield from rec(nc, nT, nU, smalls + new_smalls)
            fam.pop()
            if state["timeout"]:
                return
    cands0 = sorted(d for d in compat[first] if d > first)
    yield from rec(cands0, {T[first]}, T[first], [])
    enum_families.last_state = state
