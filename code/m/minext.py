"""Agent M: (1) greedily MINIMISE a double failure at P while keeping a property:
     crit T     : double failure and Conjecture T fails (no Pi item on no cycle of G(S^x) and G(S^x'))
     crit Tstar : double failure and no Pi item has S_pp == 0 at both orientations;
(2) EXTEND the minimised family by o-items for P (they never enter M_0(P)) until every PM edge is a T
    (Hole-1 setting), keeping strong validity; then greedily add further o-items (saturation w.r.t. o).
usage: minext.py cand.jsonl idx crit out.jsonl [rngseed]"""
import sys, os, json, random
from itertools import combinations
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tlib
from tlib import fz, fails

fn, idx, crit, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
rng = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
d = [json.loads(l) for l in open(fn)][idx]
F = [(fz(A), fz(B)) for A, B in d["family"]]
a, b = len(F[0][0]), len(F[0][1]); NX = a + b - 1
pmap = {}
for A, B in F:
    u, w = sorted(A & B); pmap[u] = w; pmap[w] = u
for u in range(NX): pmap.setdefault(u, u ^ 1)
PM = {fz((u, pmap[u])) for u in range(NX)}
x = d["x"]; xp = pmap[x]


def prop(G):
    if not (fails(G, x, pmap, rng, 3) and fails(G, xp, pmap, rng, 3)): return False
    Pi = tlib.classes(G, x, pmap)[0]; t = len(Pi)
    common = None
    for z in (x, xp):
        dr = [tlib.pencil(G, z, pmap, tlib.rand_beta(pmap, rng)) for _ in range(2)]
        Gs = tlib.support([q[2] for q in dr], t)
        A_ = set(tlib.on_no_cycle(Gs)[0]) if crit == "T" else {i for i in range(t) if not Gs[i][i]}
        common = A_ if common is None else common & A_
    return not common


assert prop(F), "input does not have the property"
changed = True
while changed:
    changed = False
    order = list(range(len(F))); rng.shuffle(order)
    for i in order:
        if i >= len(F): continue
        G = F[:i] + F[i + 1:]
        if prop(G):
            F = G; changed = True; break
print("minimised m =", len(F), "t =", len(tlib.classes(F, x, pmap)[0]), flush=True)
core = list(F)


def bad(i, j):
    W = i[0] & j[1]
    return len(W) < 2 or W in PM


pool = []
for T in PM:
    for r in range(NX):
        if r in T: continue
        rest = [z for z in range(NX) if z not in T and z != r]
        for S in combinations(rest, a - 2):
            C = [z for z in rest if z not in S]
            it = (fz(T) | fz(S), fz(T) | fz(C))
            if not any(tlib.classes([it], x, pmap)): pool.append(it)   # o-items for P only
rng.shuffle(pool)
missing = lambda G: PM - {A & B for A, B in G}
for it in sorted(pool, key=lambda it: (it[0] & it[1]) not in missing(F)):
    if all(not bad(it, j) and not bad(j, it) for j in F):
        F.append(it)
print("extended m =", len(F), "missing T's:", [sorted(q) for q in missing(F)], flush=True)
assert prop(F)
with open(out, "a") as f:
    f.write(json.dumps(dict(name=f"{crit}_fail_core_{a}_{b}", a=a, b=b, x=x, family=[[sorted(A), sorted(B)] for A, B in core])) + "\n")
    f.write(json.dumps(dict(name=f"{crit}_fail_ext_{a}_{b}", a=a, b=b, x=x, family=[[sorted(A), sorted(B)] for A, B in F])) + "\n")
