"""Referee: exhaustive small families. Item 0 is fixed (the symmetric group acts transitively on items).
For every valid family {item0} + (m-1 further items) with m <= mmax on ground [N]:
  - bound check, Lemma N (meet-form det nonzero, retried with fresh randomness on zero),
  - C1 and O' hypotheses -> conclusions (recorded as counts).
Usage: py t5_exhaustive.py a b N mmax"""
import sys, json, random, time
from itertools import combinations
import rgf, rfam, rmat
from rfam import pc, elems, Fam

a, b, N, mmax = map(int, sys.argv[1:5])
n = a + b - 2
rng = random.Random(4242)
items = []
for Y in combinations(range(N), n):
    for T in combinations(Y, 2):
        rest = [x for x in Y if x not in T]
        for S in combinations(rest, a - 2):
            C = [x for x in rest if x not in S]
            items.append((rfam.bits(T) | rfam.bits(S), rfam.bits(T) | rfam.bits(C)))
it0 = items[0]
others = items[1:]


class Global:
    def __init__(self):
        self.phi = rmat.random_phi(rng, N, n)
        self.F = rmat.random_F(rng, n)
        self.cache = {}
        self.dc = {}

    def entry(self, I, J):
        key = (I, J)
        if key in self.cache:
            return self.cache[key]
        A, B = I[0], J[1]
        X = A & B
        s = 0
        if pc(X) <= 2:
            for Q in combinations(elems(A), 2):
                qm = rfam.bits(Q)
                if X & ~qm:
                    continue
                Z = (A & ~qm) | B
                if Z not in self.dc:
                    self.dc[Z] = rmat.det_cols([self.phi[z] for z in elems(Z)], n)
                d = self.dc[Z]
                if d:
                    fv = rmat.Fval(self.F, self.phi[Q[0]], self.phi[Q[1]])
                    s ^= rgf.mul(fv, d)
        self.cache[key] = s
        return s

    def det(self, fam):
        return rgf.det([[self.entry(I, J) for J in fam] for I in fam])


G = Global()
stats = {"a": a, "b": b, "N": N, "items": len(items), "valid_families": {}, "bound_viol": 0,
         "detM_zero_after_retries": 0, "C1_hyp": 0, "C1_det_zero": 0}
zero_examples = []
t0 = time.time()


def check(fam_items):
    fam = Fam(fam_items)
    m = fam.m
    stats["valid_families"][m] = stats["valid_families"].get(m, 0) + 1
    if m > rfam.f_bound(a, b):
        stats["bound_viol"] += 1
    if G.det(fam_items) == 0:
        ok = False
        for _ in range(3):
            ctx = rmat.Ctx(fam, a, b, rmat.random_phi(rng, N, n))
            if rgf.det(ctx.M(rmat.random_F(rng, n))):
                ok = True
                break
        if not ok:
            stats["detM_zero_after_retries"] += 1
            zero_examples.append([(elems(A), elems(B)) for A, B in fam_items])
    arcs = rmat.c1_arcs(fam)
    if rmat.acyclic(m, arcs):
        stats["C1_hyp"] += 1


def extend(cur, start):
    check(cur)
    if len(cur) == mmax:
        return
    for t in range(start, len(others)):
        it = others[t]
        Ts = {A & B for A, B in cur}
        U = 0
        for x in Ts:
            U |= x
        if rfam.can_add(cur, Ts, U, it):
            extend(cur + [it], t + 1)


extend([it0], 0)
stats["sec"] = round(time.time() - t0, 1)
stats["zero_examples"] = zero_examples[:5]
print(json.dumps(stats))
