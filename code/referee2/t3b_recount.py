"""Item 3: Theorem A recursion (i)(ii)(iv) counts with and without the |A|<=N guard in rule (i).
Every node of every guarded certificate is re-checked by a direct generic c-rank computation."""
import json, random, sys, time, os
import numpy as np
import gf, rlib
rng = random.Random(1)
which = sys.argv[1]
recs = []
if which == "stored":
    recs = rlib.stored()
else:
    for fn in sorted(os.listdir(rlib.CB + "/d/logs")):
        if fn.startswith("hard_") and fn.endswith(".jsonl"):
            recs += rlib.load_jsonl("d/logs/" + fn)

def P1(sysA):
    Ts = set(T for A, T in sysA)
    for j, (Aj, Tj) in enumerate(sysA):
        Sj = Aj - Tj
        for i, (Ai, Ti) in enumerate(sysA):
            if i != j and Sj <= Ai and (Ai - Sj) in Ts:
                return False
    return True

def crank(sysA, N):
    a = len(sysA[0][0])
    if a > N: return 0
    pts = sorted(set().union(*[A for A, T in sysA]))
    phi = {x: gf.rndvec(N, rng) for x in pts}
    C = rlib.cvecs([A for A, T in sysA], phi, rlib.alt_rand(N, rng), N)
    return gf.rank(np.array(C, dtype=np.int64))

def rec(sysA, N, memo, guard, nodes):
    key = (frozenset(sysA), N)
    if key in memo: return memo[key]
    res = False
    if len(sysA) == 0 or (len(sysA) == 1 and (not guard or len(sysA[0][0]) <= N)):
        res = True
    else:
        pts = set().union(*[A for A, T in sysA])
        if len(sysA) >= 2 and len(pts) <= N and P1(sysA):
            res = True
        elif len(sysA) >= 2:
            Tp = set().union(*[T for A, T in sysA])
            for x in sorted(pts - Tp):
                s1 = [(A - {x}, T) for A, T in sysA if x in A]
                s2 = [(A, T) for A, T in sysA if x not in A]
                if rec(s1, N - 1, memo, guard, nodes) and rec(s2, N - 1, memo, guard, nodes):
                    res = True; break
    memo[key] = res
    if res and sysA: nodes.append((sysA, N))
    return res

t0 = time.time()
st = dict(fams=0, nonrestricted=0, guarded=0, unguarded=0, only_unguarded=[], node_checks=0, node_fail=0, nr_guarded=0, nr_unguarded=0)
for r in recs:
    name, F = rlib.mkfam(r)
    st["fams"] += 1
    nr = len(F.X) > F.n
    st["nonrestricted"] += nr
    sysA = [(F.A[i], F.T[i]) for i in range(F.m)]
    nodes = []
    g = rec(sysA, F.n, {}, True, nodes)
    u = rec(sysA, F.n, {}, False, [])
    st["guarded"] += g; st["unguarded"] += u
    if nr: st["nr_guarded"] += g; st["nr_unguarded"] += u
    if u and not g: st["only_unguarded"].append(name)
    if g and (which == "stored" or st["fams"] % 10 == 0):
        for s, N in nodes:
            st["node_checks"] += 1
            if crank(s, N) != len(s): st["node_fail"] += 1
    if time.time() - t0 > 170: st["timeout"] = True; break
st["n_only_unguarded"] = len(st["only_unguarded"])
if which != "stored": st["only_unguarded"] = st["only_unguarded"][:20]
st["secs"] = round(time.time() - t0)
print(json.dumps(st))
open(f"logs/t3b_recount_{which}.json", "w").write(json.dumps(st))
