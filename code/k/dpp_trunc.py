"""D'' leading coefficients via truncated bivariate power series (exact).
Same h(eps, delta) as dpp.py.  Entries of H are polynomials in (eps, delta) truncated at eps^E, delta^Dd.
Gaussian elimination with full pivoting on units (nonzero constant term); the left-over block whose
entries all lie in (eps, delta) is expanded by brute force (Leibniz) if small.
Prints the truncated det: coefficients c[i][j], i < E, j < Dd.  usage: dpp_trunc.py fam.jsonl idx x0 x1 E Dd"""
import sys, os, json, random
from itertools import permutations
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, rnd, valid, mul, inv
from itools import pair, vertex_sums_zero
rng = random.Random(6)
fn, idx, x0, x1, E, Dd = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
d = [json.loads(l) for l in open(fn)][idx]; fam = Fam(d["family"]); assert valid(fam)
pm = {}
for t in fam.Tset:
    u, w = sorted(t); pm[u] = w; pm[w] = u
x0p, x1p = pm[x0], pm[x1]; P0, P1 = pair(x0, x0p), pair(x1, x1p)
Kc = [w for w in fam.X if w not in (x0, x0p, x1, x1p)]
beta = {pair(w, pm[w]): rnd(rng) for w in Kc}; A = {w: rnd(rng) for w in Kc}; B = {w: rnd(rng) for w in Kc}
Z = lambda: [[0] * Dd for _ in range(E)]
h = {}
def add(e, i, j, v):
    h.setdefault(e, Z())[i][j] ^= v
for Q, bq in beta.items():
    q, qb = sorted(Q)
    for e in (Q, pair(x0p, q), pair(x0p, qb)): add(e, 0, 0, bq)
for w in Kc:
    for e in (pair(x0, w), pair(w, pm[w]), pair(pm[w], x0p), P0): add(e, 1, 0, A[w])
    for e in (pair(x1, w), pair(w, pm[w]), pair(pm[w], x1p), P1): add(e, 0, 1, B[w])
def smul(p, q):
    r = Z()
    for i in range(E):
        for j in range(Dd):
            if p[i][j]:
                for k in range(E - i):
                    for l in range(Dd - j):
                        if q[k][l]: r[i + k][j + l] ^= mul(p[i][j], q[k][l])
    return r
def sadd(p, q): return [[p[i][j] ^ q[i][j] for j in range(Dd)] for i in range(E)]
def sinv(p):
    """inverse of a unit"""
    c = inv(p[0][0]); r = Z(); r[0][0] = c
    # Newton-free: solve r * p = 1 coefficientwise in graded order
    for tot in range(1, E + Dd):
        for i in range(E):
            j = tot - i
            if j < 0 or j >= Dd: continue
            s_ = 0
            for k in range(i + 1):
                for l in range(j + 1):
                    if (k, l) != (0, 0) and p[k][l] and r[i - k][j - l]: s_ ^= mul(p[k][l], r[i - k][j - l])
            r[i][j] = mul(s_, c)
    return r
def nz(p): return any(any(r) for r in p)
m = fam.m
H = [[None] * m for _ in range(m)]
for i in range(m):
    for j in range(m):
        if i == j: H[i][j] = [row[:] for row in h.get(fam.T[i], Z())]
        else:
            W = fam.W(i, j); assert len(W) >= 2
            H[i][j] = [row[:] for row in h.get(W, Z())] if len(W) == 2 else Z()
detv = Z(); detv[0][0] = 1
rows = list(range(m)); cols = list(range(m))
while rows:
    piv = next(((r, c) for r in rows for c in cols if H[r][c][0][0]), None)
    if piv is None: break
    r, c = piv; p = H[r][c]; detv = smul(detv, p); ip = sinv(p)
    rows.remove(r); cols.remove(c)
    for r2 in rows:
        if nz(H[r2][c]):
            f = smul(H[r2][c], ip)
            for c2 in cols:
                if nz(H[r][c2]): H[r2][c2] = sadd(H[r2][c2], smul(f, H[r][c2]))
left = len(rows)
if left:
    assert left <= 7, left
    tot = Z()
    for perm in permutations(cols):
        term = Z(); term[0][0] = 1
        for r, c in zip(rows, perm):
            term = smul(term, H[r][c])
            if not nz(term): break
        tot = sadd(tot, term)
    detv = smul(detv, tot)
tP0 = sum(1 for T in fam.T if T == P0); tP1 = sum(1 for T in fam.T if T == P1)
print(json.dumps(dict(name=d.get("name"), m=m, x0=x0, x1=x1, t_P0=tP0, t_P1=tP1, leftover_block=left,
                      nonzero_coeffs=[(i, j) for i in range(E) for j in range(Dd) if detv[i][j]])))
