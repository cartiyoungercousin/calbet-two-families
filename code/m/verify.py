"""Agent M: independent verification of a candidate double failure.

(1) PM consistency and literal strong validity (own code: |A|=a, |B|=b, A∩B in PM, |A∪B| = n,
    for i != j: |A_i∩B_j| >= 2 and A_i∩B_j not a PM edge), plus literal validity (pmlib.valid_literal);
(2) EXACT det M_0(x), det M_0(x') as polynomials over GF(2)[a', beta] (sympy DomainMatrix, own
    construction of M_0 from the brief's definition -- not tlib, not itools);
(3) the same at random GF(2^16) points with the referee-4 itools.M0 / r4lib.det;
(4) for each p in Pi: does (F \\ Pi) ∪ {p} fail at both orientations (exact)?  (Lemma K4 / Conj. K)
(5) type-A test (tlib support digraph): Pi items on no cycle at x and at x'.
usage: verify.py file.jsonl [idx]"""
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "referee4")); sys.path.insert(0, os.path.join(HERE, "..", "k"))
from sympy import symbols, GF
from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import GF as GFd
import tlib
from tlib import fz
from r4lib import Fam, det, rnd
import itools
from pmlib import valid_literal

fn = sys.argv[1]; idx = int(sys.argv[2]) if len(sys.argv) > 2 else 0
d = [json.loads(l) for l in open(fn)][idx]
items = [(fz(A), fz(B)) for A, B in d["family"]]
a, b = len(items[0][0]), len(items[0][1]); n = a + b - 2; NX = n + 1
pmap = {}
for A, B in items:
    u, w = sorted(A & B); pmap[u] = w; pmap[w] = u
for u in range(NX): pmap.setdefault(u, u ^ 1)
PM = {fz((u, pmap[u])) for u in range(NX)}
assert all(pmap[pmap[u]] == u and pmap[u] != u for u in range(NX)), "pmap not a perfect matching"
assert len(PM) == NX // 2
ok = all(len(A) == a and len(B) == b and (A & B) in PM and len(A | B) == n for A, B in items)
for i, (Ai, Bi) in enumerate(items):
    for j, (Aj, Bj) in enumerate(items):
        if i != j:
            W = Ai & Bj
            ok &= len(W) >= 2 and W not in PM
print("strong-valid:", ok, " literal-valid:", valid_literal(items), " m =", len(items), " (a,b) =", (a, b),
      " T's present:", sorted(tuple(sorted(t)) for t in {A & B for A, B in items}))

x = d["x"]; xp = pmap[x]
avars = {w: symbols(f"a{w}") for w in range(NX)}
bvars = {Q: symbols("b%d_%d" % tuple(sorted(Q))) for Q in PM}
gens = list(avars.values()) + list(bvars.values())
R = GFd(2)[tuple(gens)] if False else None
from sympy.polys.rings import ring
Rg, *G = ring(",".join(str(g) for g in gens), GFd(2))
gmap = dict(zip([str(g) for g in gens], G))
A_ = {w: gmap[f"a{w}"] for w in range(NX)}
B_ = {Q: gmap["b%d_%d" % tuple(sorted(Q))] for Q in PM}


def M0_exact(F, x):
    """M_0(x) straight from the brief: diag sigma on Pi, beta_T on al/be; x-arcs a'_u
    (Pi->be, al->Pi, al->be); x'-arcs beta_Q(u) (Pi->al, be->Pi); everything else 0."""
    xp = pmap[x]; P = fz((x, xp))
    cl = []
    for A, B in F:
        cl.append("Pi" if A & B == P else "al" if (x in A - B and xp in B - A) else "be" if (x in B - A and xp in A - B) else "o")
    hard = [i for i in range(len(F)) if cl[i] != "o"]
    K = [w for w in range(NX) if w not in (x, xp)]
    sig = Rg.zero
    for w in K: sig += A_[w]
    rows = []
    for i in hard:
        row = []
        for j in hard:
            if i == j:
                row.append(sig if cl[i] == "Pi" else B_[F[i][0] & F[i][1]]); continue
            W = F[i][0] & F[j][1]; e = Rg.zero
            if len(W) == 2 and x in W and (cl[i], cl[j]) in (("Pi", "be"), ("al", "Pi"), ("al", "be")):
                (u,) = W - {x}; e = A_[u]
            elif len(W) == 2 and xp in W and (cl[i], cl[j]) in (("Pi", "al"), ("be", "Pi")):
                (u,) = W - {xp}; e = B_[fz((u, pmap[u]))]
            row.append(e)
        rows.append(row)
    return rows, [cl[i] for i in hard]


EXACT_MAX = int(os.environ.get("EXACT_MAX", "16"))


def exact_det(F, x):
    """exact polynomial det if M_0 is small; otherwise 30 evaluations of the SAME matrix over
    GF(2^16) (Schwartz-Zippel; a nonzero value certifies det != 0; 30 zeros => error < (deg/65535)^30)"""
    rows, cls = M0_exact(F, x)
    if "Pi" not in cls: return None
    if len(rows) > EXACT_MAX:
        for _ in range(30):
            pt = {g: rnd(rng0) for g in G}
            vals = [[0 if e == Rg.zero else evalGF(e, pt) for e in row] for row in rows]
            if det(vals): return 1
        return 0
    M = DomainMatrix(rows, (len(rows), len(rows)), Rg.to_domain())
    return M.det()


from r4lib import mul as gmul
rng0 = random.Random(99)


def evalGF(poly, pt):
    acc = 0
    for mon, c in poly.terms():
        v = 1
        for g, e in zip(G, mon):
            for _ in range(e): v = gmul(v, pt[g])
        acc ^= v
    return acc


for z in (x, xp):
    D = exact_det(items, z)
    print(f"det M_0({z}) == 0 over GF(2)[a',beta] (exact if size <= {EXACT_MAX}, else 30-point Schwartz-Zippel):", D == 0)
rng = random.Random(7)
fam = Fam([(sorted(A), sorted(B)) for A, B in items]); itools.partner = lambda f_, u: pmap[u]
for z in (x, xp):
    K = [w for w in fam.X if w not in (z, pmap[z])]
    vals = [det(itools.M0(fam, z, {w: rnd(rng) for w in K}, {itools.pair(w, pmap[w]): rnd(rng) for w in K})[0]) for _ in range(6)]
    print(f"referee-4 M0({z}): det at 6 random GF(2^16) points:", vals)
Pi, al, be = tlib.classes(items, x, pmap)
print("t =", len(Pi), "|al| =", len(al), "|be| =", len(be))
for p in Pi:
    Fp = [it for i, it in enumerate(items) if i not in Pi or i == p]
    print(f"  p = item {p}: (F\\Pi)u{{p}} exact fails at x: {exact_det(Fp, x) == 0}, at x': {exact_det(Fp, xp) == 0}")
for z in (x, xp):
    draws = [tlib.pencil(items, z, pmap, tlib.rand_beta(pmap, rng)) for _ in range(2)]
    t = len(draws[0][0]); Gs = tlib.support([dd[2] for dd in draws], t)
    acyc, _ = tlib.on_no_cycle(Gs)
    print(f"orientation {z}: zero diagonals {[draws[0][0][i] for i in range(t) if not Gs[i][i]]}, Pi items on no cycle {[draws[0][0][i] for i in acyc]},"
          f" structurally singular {not tlib.has_cycle_cover(Gs)}")
    print("   support digraph rows:", ["".join("1" if Gs[i][j] else "." for j in range(t)) for i in range(t)])
