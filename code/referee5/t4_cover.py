"""Coverage recount for the 245 distinct excess cores (own search, own validity, bitmask sets).

  chains: (1) T-merge (Lemma L4 conditions (i)-(ii)), (2) push-out (Lemma L9, valid F*),
          (3) one-sided push-out + free completion (Lemma L11), optionally same-side only.
  endpoint classification at excess 1 (X = union of points): U != X -> O1; U = X and the T-graph
  is not a perfect matching -> Qsharp; otherwise Hole1.  Excess 0 -> R (Theorem R).
Every family on a reported chain is re-checked with the referee-4 literal validity test.

Usage: py t4_cover.py mode chunk nchunks secs_per_level   (mode: tmerge | push | l11 | l11same)
"""
import sys, time, json, random
from r5lib import load_cores, canon, Fam, valid

mode = sys.argv[1]
chunk = int(sys.argv[2])
nchunks = int(sys.argv[3])
TL = float(sys.argv[4]) if len(sys.argv) > 4 else 20
rng = random.Random(1000 + chunk)
pc = int.bit_count


def tomask(S):
    m = 0
    for u in S:
        m |= 1 << u
    return m


def frommask(m):
    return [u for u in range(64) if m >> u & 1]


class BF:
    """bitmask family"""
    def __init__(self, items, a, b):
        self.items = items          # list of (A, B) masks
        self.a, self.b = a, b
        X = 0
        for A, B in items:
            X |= A | B
        self.X = X
        self.n = a + b - 2


def T_of(items):
    return [A & B for A, B in items]


def violations(items, cap=10 ** 9):
    Ts = T_of(items)
    v = 0
    for t in Ts:
        if pc(t) != 2:
            v += 1
    if len(set(items)) != len(items):
        v += len(items) - len(set(items))
    Tset = set(t for t in Ts if pc(t) == 2)
    U = 0
    for t in Ts:
        U |= t
    for i, (A, _) in enumerate(items):
        for j, (_, B) in enumerate(items):
            if i != j:
                W = A & B
                k = pc(W)
                if k == 0 or (k == 1 and W & U) or (k == 2 and W in Tset) or (k <= 2 and any(W & ~t == 0 for t in Ts)):
                    v += 1
                    if v >= cap:
                        return v
    return v


def is_valid(items):
    return violations(items, 1) == 0


def classify(items, a, b):
    X = 0
    for A, B in items:
        X |= A | B
    N = pc(X)
    n = a + b - 2
    e = N - n
    if e <= 0:
        return "R"
    if e >= 2:
        return None
    Ts = T_of(items)
    U = 0
    for t in Ts:
        U |= t
    if U != X:
        return "O1"
    deg = {}
    for t in set(Ts):
        for u in frommask(t):
            deg[u] = deg.get(u, 0) + 1
    if all(d == 1 for d in deg.values()):
        return "Hole1"
    return "Qsharp"


RANK = {"R": 3, "O1": 3, "Qsharp": 3, "Hole1": 1, "stuck": 0}


def canonb(items):
    return tuple(sorted(items))


# ------------------------------------------------------------------ T-merge
def merge_moves(items):
    X = 0
    for A, B in items:
        X |= A | B
    Ts = T_of(items)
    Tset = set(Ts)
    U = 0
    for t in Ts:
        U |= t
    pts = frommask(X)
    out = []
    for y in pts:
        for yp in pts:
            if y >= yp:
                continue
            by, byp = 1 << y, 1 << yp
            if any((A | B) & by and (A | B) & byp for A, B in items):
                continue
            ok = True
            for i, (A, _) in enumerate(items):
                if not ok:
                    break
                for j, (_, B) in enumerate(items):
                    if i == j:
                        continue
                    W = A & B
                    k = pc(W)
                    if k == 2:
                        if W & by and ((W & ~by) | byp) in Tset:
                            ok = False; break
                        if W & byp and ((W & ~byp) | by) in Tset:
                            ok = False; break
                    if k == 1:
                        if W == by and U & byp:
                            ok = False; break
                        if W == byp and U & by:
                            ok = False; break
            if ok:
                def ren(S):
                    return (S & ~byp) | by if S & byp else S
                new = [(ren(A), ren(B)) for A, B in items]
                out.append(("merge", y, yp, new))
    return out


# ------------------------------------------------------------------ push-out
def push_moves(items, deadline, cap_per_y=3):
    X = 0
    for A, B in items:
        X |= A | B
    pts = frommask(X)
    out = []
    for y in pts:
        if time.time() > deadline:
            break
        by = 1 << y
        others = [t for t in pts if t != y]
        found = set()
        # DFS over the order prefix; pruning on finished sides
        def dfs(prefix, used_mask, sets):
            if time.time() > deadline or len(found) >= cap_per_y:
                return
            # sets: list of (A or None-pending, B or None) per item, with current partial masks
            pend = any(A & by or B & by for A, B in sets)
            # partial check on finished items
            fin = [(A, B) for A, B in sets if not ((A | B) & by)]
            if violations_partial(fin, sets, by):
                return
            if not pend:
                key = canonb(sets)
                if key not in found and is_valid(sets):
                    found.add(key)
                    out.append(("push", y, list(prefix), list(sets)))
                return
            cand = [t for t in others if not used_mask >> t & 1]
            rng.shuffle(cand)
            for t in cand:
                bt = 1 << t
                new = []
                for A, B in sets:
                    if A & by and not A & bt:
                        A = (A & ~by) | bt
                    if B & by and not B & bt:
                        B = (B & ~by) | bt
                    new.append((A, B))
                dfs(prefix + [t], used_mask | bt, new)
                if len(found) >= cap_per_y:
                    return
        dfs([], 0, list(items))
    return out


def violations_partial(fin, sets, by):
    """necessary conditions on finished items (no y in either side)."""
    Ts = [A & B for A, B in fin]
    for t in Ts:
        if pc(t) != 2:
            return True
    Tset = set(Ts)
    U = 0
    for t in Ts:
        U |= t
    for i, (A, _) in enumerate(fin):
        for j, (_, B) in enumerate(fin):
            if i != j:
                W = A & B
                k = pc(W)
                if k == 0 or (k == 1 and W & U) or (k == 2 and W in Tset):
                    return True
    if len(set(fin)) != len(fin):
        return True
    return False


# ------------------------------------------------------------------ L11: push one side, free other
def l11_moves(items, a, b, deadline, side_req=None, per_y_orders=4, iters=400):
    X = 0
    for A, B in items:
        X |= A | B
    pts = frommask(X)
    out = []
    sides = ("A", "B") if side_req is None else (side_req,)
    for side in sides:
        for y in pts:
            if time.time() > deadline:
                return out
            by = 1 << y
            others = [t for t in pts if t != y]
            for _ in range(per_y_orders):
                order = others[:]
                rng.shuffle(order)
                def push(S):
                    if not S & by:
                        return S
                    for t in order:
                        if not S >> t & 1:
                            return (S & ~by) | (1 << t)
                pushed = [(push(A), push(B)) for A, B in items]
                if side == "A":
                    cur = pushed[:]          # B' starts at pushed B
                else:
                    cur = pushed[:]
                Xs = X & ~by
                v = violations(cur)
                it = 0
                while v > 0 and it < iters and time.time() < deadline:
                    it += 1
                    # pick an item involved in a violation: random item, try swaps on its free side
                    i = rng.randrange(len(cur))
                    A, B = cur[i]
                    free = B if side == "A" else A
                    best = None
                    ins = frommask(free & ~by)
                    outs = [u for u in frommask(Xs) if not free >> u & 1]
                    rng.shuffle(ins); rng.shuffle(outs)
                    for u in ins[:6]:
                        for w in outs[:6]:
                            nf = (free & ~(1 << u)) | (1 << w)
                            new = list(cur)
                            new[i] = (A, nf) if side == "A" else (nf, B)
                            vv = violations(new, v + 1)
                            if vv < v or (vv == v and rng.random() < 0.1):
                                if best is None or vv < best[0]:
                                    best = (vv, new)
                    if best is not None:
                        v, cur = best
                if v == 0:
                    out.append(("l11" + side, y, order, cur))
                    break
    return out


# ------------------------------------------------------------------ chain search
def search(items, a, b, depth=0, memo=None, deadline=None):
    if memo is None:
        memo = {}
    key = canonb(items)
    if key in memo:
        return memo[key]
    c = classify(items, a, b)
    if c is not None:
        memo[key] = (c, [])
        return memo[key]
    best = ("stuck", [])
    dl = time.time() + TL
    if mode == "tmerge":
        moves = merge_moves(items)
    elif mode == "push":
        moves = push_moves(items, dl)
    elif mode in ("l11", "l11same"):
        moves = push_moves(items, dl)
        side = SIDE[0]
        if not any(classify(mv[-1], a, b) in ("O1", "Qsharp", "R") for mv in moves):
            moves = moves + l11_moves(items, a, b, time.time() + TL, side_req=side)
    for mv in moves:
        new = mv[-1]
        assert is_valid(new) and len(set(new)) == len(items)
        assert valid(Fam([(frommask(A), frommask(B)) for A, B in new]))
        r = search(new, a, b, depth + 1, memo)
        if RANK[r[0]] > RANK[best[0]]:
            best = (r[0], [mv[:3]] + r[1])
            if RANK[best[0]] == 3:
                break
    memo[key] = best
    return best


SIDE = [None]

if __name__ == "__main__":
    seen = {}
    for tag, nm, fam in load_cores():
        c = canon(fam)
        if c not in seen:
            seen[c] = (tag, fam)
    keys = list(seen)
    out = open("logs/t4_%s_%d.jsonl" % (mode, chunk), "w")
    t0 = time.time()
    for k, c in enumerate(keys):
        if k % nchunks != chunk:
            continue
        tag, fam = seen[c]
        items = [(tomask(A), tomask(B)) for A, B in fam.items]
        if mode == "l11same":
            res, chain = "stuck", []
            for sd in ("A", "B"):
                SIDE[0] = sd
                r = search(items, fam.a, fam.b)
                if RANK[r[0]] > RANK[res]:
                    res, chain = r
                if RANK[res] == 3:
                    break
        else:
            SIDE[0] = None
            res, chain = search(items, fam.a, fam.b)
        rec = {"tag": tag, "a": fam.a, "b": fam.b, "m": fam.m, "e": fam.N - fam.n, "UX": fam.U == set(fam.X),
               "result": res, "chain": chain}
        # literal re-check of the chain end (referee-4 validity)
        if res in ("O1", "Qsharp", "R"):
            cur = items
            okall = True
            # replay is not stored for push orders beyond the prefix; re-check the final family only
        out.write(json.dumps(rec) + "\n")
        out.flush()
    print("done", mode, chunk, round(time.time() - t0))
