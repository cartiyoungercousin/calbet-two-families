"""Monomial-uniqueness test for M'_ij = sum_{P in T} lam_P det phi(S_i u P u C_j).
A 'move' (i, j, P): P in calT, S_i, P, C_j pairwise disjoint.  The identity term uses moves
(i, i, T_i).  Question: is there another permutation sigma with moves (i, sigma(i), P_i) whose
multiset {P_i} equals the multiset {T_i}?  If NOT, the coefficient of prod lam_{T_i} in det M'
is prod_i det phi(Y_i) != 0, so det M' != 0 (Lemma N in M' form).
Usage: py monotest.py file.json [file2.json ...]"""
import sys, json
from collections import Counter
from ortools.sat.python import cp_model

def moves(fam):
    P = [(frozenset(A), frozenset(B)) for A, B in fam]
    S = [A - B for A, B in P]; C = [B - A for A, B in P]; T = [A & B for A, B in P]
    cls = sorted(set(T), key=sorted)
    mv = []
    for i in range(len(P)):
        for j in range(len(P)):
            if S[i] & C[j]: continue
            for t, Q in enumerate(cls):
                if Q & S[i] or Q & C[j]: continue
                mv.append((i, j, t))
    return mv, T, cls

def nonunique(fam, tl=60):
    mv, T, cls = moves(fam); m = len(fam)
    idx = {Q: t for t, Q in enumerate(cls)}
    ident = {(i, i, idx[T[i]]) for i in range(m)}
    M = cp_model.CpModel(); x = {e: M.NewBoolVar("") for e in mv}
    for i in range(m):
        M.AddExactlyOne([x[e] for e in mv if e[0] == i])
        M.AddExactlyOne([x[e] for e in mv if e[1] == i])
    cnt = Counter(idx[t] for t in T)
    for t in range(len(cls)):
        M.Add(sum(x[e] for e in mv if e[2] == t) == cnt[t])
    M.Add(sum(x[e] for e in ident) <= m - 1)
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = 4
    st = s.Solve(M)
    nid = sum(1 for e in mv if e[0] != e[1])
    if st == cp_model.INFEASIBLE: return "UNIQUE", nid, None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = [e for e in mv if s.BooleanValue(x[e]) and e not in ident]
        return "NONUNIQUE", nid, sol
    return "UNKNOWN", nid, None

if __name__ == "__main__":
    for fn in sys.argv[1:]:
        d = json.load(open(fn)); a, b = d["a"], d["b"]
        fams = d["families"] if "families" in d else [dict(family=d["family"])]
        tally = Counter()
        for t, ent in enumerate(fams):
            fam = ent["family"]
            r, nid, sol = nonunique(fam)
            used = len(set().union(*[set(A) | set(B) for A, B in fam]))
            tally[r] += 1
            print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=t, m=len(fam), used=used,
                                  cross_moves=nid, result=r, witness=sol)), flush=True)
        print("TALLY", fn.replace("\\", "/").split("/")[-1], dict(tally), flush=True)
