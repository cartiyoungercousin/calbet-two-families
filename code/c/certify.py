"""Independent certificate checker (no solver, no shared code).
For a valid family, a 'move' is (i, j, P): P in calT = {A_k & B_k}, and S_i = A_i - B_i, P, C_j = B_j - A_j
pairwise disjoint.  det M' = sum over realizations (permutation sigma, labels P_i with (i, sigma(i), P_i)
moves) of +- prod lam_{P_i} prod det phi(S_i u P_i u C_sigma(i)).  If some label-count vector has exactly
one realization, det M' != 0 (generic phi), hence |I| <= g(n, a-2) by Lemma R.
Candidates: R*(order) = identity with each row taking its least diagonal-allowed label; we count all
realizations with that count vector by exhaustive DFS (stop at 2).
Usage: py certify.py orders file.json ..."""
import sys, json, random
from collections import Counter

def check_valid(fam, a, b):
    P = [(frozenset(A), frozenset(B)) for A, B in fam]
    T = [A & B for A, B in P]
    if any(len(A) != a or len(B) != b or len(t) != 2 for (A, B), t in zip(P, T)): return False
    for i in range(len(P)):
        for j in range(len(P)):
            if i != j and any(P[i][0] & P[j][1] <= t for t in T): return False
    return True

def count_realizations(m, opts, need, cap=2, budget=2_000_000):
    used = [False] * m; need = dict(need); found = [0]; steps = [0]
    def dfs(i):
        if found[0] >= cap or steps[0] > budget: return
        steps[0] += 1
        if i == m: found[0] += 1; return
        for (j, t) in opts[i]:
            if not used[j] and need.get(t, 0) > 0:
                used[j] = True; need[t] -= 1
                dfs(i + 1)
                used[j] = False; need[t] += 1
    dfs(0)
    return found[0], steps[0] > budget

def certify(fam, orders, rng):
    P = [(frozenset(A), frozenset(B)) for A, B in fam]; m = len(P)
    S = [A - B for A, B in P]; C = [B - A for A, B in P]; T = [A & B for A, B in P]
    cls = sorted(set(T), key=sorted)
    opts = [[(j, t) for j in range(m) if not (S[i] & C[j]) for t, Q in enumerate(cls) if not (Q & S[i]) and not (Q & C[j])] for i in range(m)]
    for r in range(orders):
        rank = list(range(len(cls))); rng.shuffle(rank)
        p = [min((t for (j, t) in opts[i] if j == i), key=lambda t: rank[t]) for i in range(m)]
        cnt, timeout = count_realizations(m, opts, Counter(p))
        if cnt == 1 and not timeout: return dict(certified=True, orders_tried=r + 1)
    return dict(certified=False, orders_tried=orders)

if __name__ == "__main__":
    R = int(sys.argv[1]); rng = random.Random(11); tot = Counter()
    for fn in sys.argv[2:]:
        d = json.load(open(fn)); a, b = d["a"], d["b"]
        fams = d["families"] if "families" in d else [dict(family=d["family"])]
        for k, ent in enumerate(fams):
            fam = ent["family"]
            if not check_valid(fam, a, b): tot["invalid"] += 1; continue
            used = len(set().union(*[set(A) | set(B) for A, B in fam]))
            res = certify(fam, R, rng); tot[(used > a + b - 2, res["certified"])] += 1
            print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=k, a=a, b=b, m=len(fam), used=used, **res)), flush=True)
    print("TOTAL (nonrestricted?, certified?):", dict(tot))
