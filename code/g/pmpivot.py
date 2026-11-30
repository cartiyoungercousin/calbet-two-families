"""Pair-pivot construction for T a perfect matching (CALBET_G.md section 3).

Fix a T-pair P = {x, x'}, K' = X - P.  v = (v_x, v_x', p), G_K' supported on T_K' (a perfect
matching of K'), q = G_K' p.  Split K' = Sa + Sb; alpha = q/v_x on Sa, beta = q/v_x' on Sb,
gamma = (alpha . p)/v_x'.  G(x,.) = alpha, G(x',.) = beta, G(x,x') = gamma.  Then G v = 0, and
gamma != 0 iff Sa splits some pair of T_K'.  Surviving off-diagonal entries: arcs labelled {x,w},
w in Sa, and {x',w}, w in Sb.  Certificate: (P, Sa) with acyclic surviving arcs.
Search by CP-SAT; every certificate is rebuilt numerically and M is checked triangular with
nonzero diagonal (gcommon.M_of).  Usage: py pmpivot.py out.jsonl set ..."""
import sys, json, random, time
import numpy as np
from gcommon import *
from ortools.sat.python import cp_model


def pm_pairs(s):
    return sorted(s.Ts)


def search(s, P, tlim=20.0):
    x, xp = elems(P)
    Kp = [u for u in range(s.N) if u not in (x, xp)]
    md = cp_model.CpModel()
    col = {u: md.NewBoolVar(f"c{u}") for u in Kp}          # True: u in Sa
    pos = [md.NewIntVar(0, s.m - 1, f"p{i}") for i in range(s.m)]
    for (i, j), (W, r) in s.arcs.items():
        if (W >> x) & 1:
            w = elems(W & ~(1 << x))[0]; md.Add(pos[i] < pos[j]).OnlyEnforceIf(col[w])
        elif (W >> xp) & 1:
            w = elems(W & ~(1 << xp))[0]; md.Add(pos[i] < pos[j]).OnlyEnforceIf(col[w].Not())
    # some pair of T_K' split
    spl = []
    for Q in s.Ts:
        if Q == P:
            continue
        u, w = elems(Q); b = md.NewBoolVar("")
        md.Add(col[u] != col[w]).OnlyEnforceIf(b); spl.append(b)
    md.AddBoolOr(spl)
    S_ = cp_model.CpSolver(); S_.parameters.max_time_in_seconds = tlim; S_.parameters.num_workers = 1
    st = S_.Solve(md)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return ("UNSAT" if st == cp_model.INFEASIBLE else "UNKNOWN"), None
    Sa = {u for u in Kp if S_.Value(col[u])}
    return "OK", Sa


def build(s, P, Sa, rng):
    x, xp = elems(P); N = s.N
    v = np.array([gf.rnd(rng) for _ in range(N)], dtype=np.int64)
    G = np.zeros((N, N), dtype=np.int64)
    q = np.zeros(N, dtype=np.int64)
    for Q in s.Ts:
        if Q == P:
            continue
        u, w = elems(Q); g = gf.rnd(rng)
        G[u, w] = G[w, u] = g
        q[u] = gf.mul(g, int(v[w])); q[w] = gf.mul(g, int(v[u]))
    ap = 0
    for u in range(N):
        if u in (x, xp):
            continue
        if u in Sa:
            G[x, u] = G[u, x] = gf.mul(int(q[u]), gf.inv(int(v[x])))
            ap ^= gf.mul(int(G[x, u]), int(v[u]))
        else:
            G[xp, u] = G[u, xp] = gf.mul(int(q[u]), gf.inv(int(v[xp])))
    gam = gf.mul(ap, gf.inv(int(v[xp])))
    G[x, xp] = G[xp, x] = gam
    assert not gf.matmul(G, v.reshape(N, 1)).any(), "G v != 0"
    return G, v, gam


def verify(s, P, Sa, rng):
    G, v, gam = build(s, P, Sa, rng)
    if gam == 0:
        return False, "gamma=0"
    M = M_of(s, G, v)
    nz = [(i, j) for (i, j) in s.arcs if M[i, j]]
    order = topo(s.m, nz)
    if order is None:
        return False, "cyclic"
    if not all(M[i, i] for i in range(s.m)):
        return False, "diag"
    return bool(gf.det(M)), "ok"


def one(name, items, a, b, rng, tlim=20.0):
    s = S(items)
    rec = dict(name=name, a=a, b=b, m=s.m, N=s.N)
    if any(pc(T) != 2 for T in s.Ts) or len(s.Ts) * 2 != s.N:
        rec["status"] = "notPM"; return rec
    tried = 0
    for P in pm_pairs(s):
        st, Sa = search(s, P, tlim)
        tried += 1
        if st == "OK":
            ok, why = verify(s, P, Sa, rng)
            rec.update(status="OK" if ok else "VERIFY_FAIL:" + why, P=elems(P), Sa=sorted(Sa), tried=tried)
            return rec
        rec.setdefault("fails", []).append(st)
    rec["status"] = "NONE"; return rec


if __name__ == "__main__":
    out = open(sys.argv[1], "w"); rng = random.Random(5)
    from collections import Counter
    for which in sys.argv[2:]:
        c = Counter(); t0 = time.time()
        for name, items, a, b in load_set(which):
            rec = one(name, items, a, b, rng)
            out.write(json.dumps(rec) + "\n"); out.flush()
            c[rec["status"]] += 1
        print(which, dict(c), round(time.time() - t0, 1), flush=True)
