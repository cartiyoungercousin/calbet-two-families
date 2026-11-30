"""Agent M: neutral random walk looking for a DOUBLE failure that is not same-p type A.

At (4,5), (5,6), (4,7) Conjecture K is exact (round 2), so by Lemma K4 ANY double failure there
(det S^x == 0 and det S^x' == 0 generically, at one T-pair P) refutes Conjecture T.
State: a strong-valid family of hard items for P = {x, x'} (o-items never enter M_0(P); deleting
items keeps strong validity), with t = |Pi| >= tmin.  Moves: add a random compatible pool item /
delete a random item.  A move is accepted iff x still fails (neutral walk on the x-failure set);
every visited state is tested at x'.  A double failure is re-verified with the referee-4 M_0.
usage: nsearch.py seedfile idx secs rngseed [tmin] [mode]
mode "singleT": walk on the x-failure set; at every double failure test T* (common zero diagonal).
mode "double" (nsearch2 behaviour): the walk keeps BOTH orientations failing (seed must double-fail)
and reports states where Conjecture T fails, i.e. no Pi item lies on no cycle of G(S^x) and of
G(S^x') (tlib support digraphs).  For (5,8), (6,7) seeds (where K-counterexamples exist)."""
import sys, os, json, random, time
from itertools import combinations
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tlib
from tlib import fails, classes, fz

fn, idx, secs, sd = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
tmin = int(sys.argv[5]) if len(sys.argv) > 5 else 2
mode = sys.argv[6] if len(sys.argv) > 6 else 'single'
crit = sys.argv[7] if len(sys.argv) > 7 else 'T'   # 'T': type A same p; 'Tstar': some p with S_pp == 0 at both
rng = random.Random(sd)
d = [json.loads(l) for l in open(fn)][idx]
items0 = [(fz(A), fz(B)) for A, B in d["family"]]
a, b = len(items0[0][0]), len(items0[0][1])
N = a + b - 1
pmap = {}
for A, B in items0:
    u, w = sorted(A & B); pmap[u] = w; pmap[w] = u
for u in range(N): pmap.setdefault(u, u ^ 1)
PM = {fz((u, pmap[u])) for u in range(N)}
# failing orientation of the seed
xs = [x for x in range(N) if fails(items0, x, pmap, rng)]
x = int(d.get("x", xs[0] if xs else 0)); xp = pmap[x]
P = fz((x, xp))


def pool():
    out = []
    for T in PM:
        for r in range(N):
            if r in T: continue
            rest = [z for z in range(N) if z not in T and z != r]
            for S in combinations(rest, a - 2):
                C = [z for z in rest if z not in S]
                A = fz(T) | fz(S); B = fz(T) | fz(C)
                it = (A, B)
                Pi, al, be = classes([it], x, pmap)
                if Pi or al or be: out.append(it)
    return out


def bad(i, j):
    W = i[0] & j[1]
    return len(W) < 2 or W in PM


def compat(it, F):
    return all(not bad(it, j) and not bad(j, it) for j in F)


POOL = pool()
Pi0, al0, be0 = classes(items0, x, pmap)
F = [items0[i] for i in Pi0 + al0 + be0]
assert fails(F, x, pmap, rng)
t0 = time.time(); steps = acc = 0; found = 0; seen = set()
while time.time() - t0 < secs:
    steps += 1
    G = list(F)
    if rng.random() < 0.5 and len(G) > 1:
        G.pop(rng.randrange(len(G)))
    else:
        cand = [it for it in rng.sample(POOL, min(60, len(POOL))) if it not in G and compat(it, G)]
        if not cand: continue
        G.append(rng.choice(cand))
    t = len(classes(G, x, pmap)[0])
    if t < tmin: continue
    if not fails(G, x, pmap, rng): continue
    if mode == "double" and not fails(G, xp, pmap, rng): continue
    F = G; acc += 1
    key = fz(F)
    if key in seen: continue
    seen.add(key)
    if mode == "double":
        common = None
        for z in (x, xp):
            dr = [tlib.pencil(F, z, pmap, tlib.rand_beta(pmap, rng)) for _ in range(2)]
            Gs = tlib.support([q[2] for q in dr], t)
            A_ = set(tlib.on_no_cycle(Gs)[0]) if crit == 'T' else {i for i in range(t) if not Gs[i][i]}
            common = A_ if common is None else common & A_
        if not common:
            found += 1
            print(json.dumps(dict(T_FAILS=crit, a=a, b=b, x=x, t=t, m=len(F), family=[[sorted(A), sorted(B)] for A, B in F])), flush=True)
            if found >= 3: break
    elif mode == "singleT":
        if fails(F, xp, pmap, rng, tries=3):
            ndouble = globals().get("ndouble", 0) + 1; globals()["ndouble"] = ndouble
            common = None
            for z in (x, xp):
                dr = [tlib.pencil(F, z, pmap, tlib.rand_beta(pmap, rng)) for _ in range(2)]
                Gs = tlib.support([q[2] for q in dr], t)
                Z_ = {i for i in range(t) if not Gs[i][i]}
                common = Z_ if common is None else common & Z_
            if not common:
                found += 1
                print(json.dumps(dict(TSTAR_FAILS=True, a=a, b=b, x=x, t=t, m=len(F), family=[[sorted(A), sorted(B)] for A, B in F])), flush=True)
                if found >= 3: break
    elif fails(F, xp, pmap, rng, tries=3):
        found += 1
        print(json.dumps(dict(DOUBLE=True, a=a, b=b, x=x, t=t, m=len(F), family=[[sorted(A), sorted(B)] for A, B in F])), flush=True)
        if found >= 3: break
print(json.dumps(dict(done=True, seed=fn.split(os.sep)[-1] + f"#{idx}", x=x, a=a, b=b, steps=steps, accepted=acc,
                      distinct=len(seen), found=found, doubles_seen=globals().get("ndouble", 0))), flush=True)
