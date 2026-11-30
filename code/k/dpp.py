"""D'' test: two-pair degeneration.  P0 = {x0, x0'}, P1 = {x1, x1'}, Kc = X - P0 - P1.
 h(eps, delta) = sum_{Q ⊆ Kc} beta_Q tri(x0'; Q)                       (order 0; P0, P1 get nothing)
              + eps   * sum_{w in Kc} a_w C4(x0, w, w̄, x0')             (covers P0 at order eps)
              + delta * sum_{w in Kc} b_w C4(x1, w, w̄, x1')             (covers P1 at order delta)
All pieces are cycles, so h lies in the cycle space; diag(T=P0) = eps*sum a, diag(T=P1) = delta*sum b.
Computes det H(h) as a bivariate polynomial (exact interpolation over GF(2^16), degree <= m in each)
and reports the lower-left support: the minimal (i,j) with nonzero coefficient, and whether the
coefficient at (t_P0, t_P1) is nonzero.   usage: dpp.py fam.jsonl idx x0 x1 [maxdeg]"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd, valid
from itools import H_matrix, vertex_sums_zero, pair, interpolate
rng = random.Random(6)
fn, idx, x0, x1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
d = [json.loads(l) for l in open(fn)][idx]; fam = Fam(d["family"]); assert valid(fam)
pm = {}
for t in fam.Tset:
    u, w = sorted(t); pm[u] = w; pm[w] = u
x0p, x1p = pm[x0], pm[x1]; P0, P1 = pair(x0, x0p), pair(x1, x1p)
Kc = [w for w in fam.X if w not in (x0, x0p, x1, x1p)]
beta = {pair(w, pm[w]): rnd(rng) for w in Kc}; A = {w: rnd(rng) for w in Kc}; B = {w: rnd(rng) for w in Kc}
from r4lib import mul
def add(h, e, v):
    h[e] = h.get(e, 0) ^ v
def build(eps, dl):
    h = {}
    for Q, bq in beta.items():
        q, qb = sorted(Q)
        for e in (Q, pair(x0p, q), pair(x0p, qb)): add(h, e, bq)
    for w in Kc:
        c = mul(eps, A[w])
        for e in (pair(x0, w), pair(w, pm[w]), pair(pm[w], x0p), P0): add(h, e, c)
        c = mul(dl, B[w])
        for e in (pair(x1, w), pair(w, pm[w]), pair(pm[w], x1p), P1): add(h, e, c)
    return h
assert vertex_sums_zero(fam.X, build(rnd(rng), rnd(rng)))
m = fam.m; D = int(sys.argv[5]) if len(sys.argv) > 5 else m
pts = []
while len(pts) < D + 1:
    e = rnd(rng)
    if e not in pts: pts.append(e)
# coefficient table: for each delta point, interpolate in eps; then interpolate each eps-coefficient in delta
rows = []
for dl in pts:
    ys = [det(H_matrix(fam, build(e, dl))) for e in pts]
    rows.append(interpolate(pts, ys))
coef = [[0] * (D + 1) for _ in range(D + 1)]
for i in range(D + 1):
    ci = interpolate(pts, [rows[k][i] for k in range(D + 1)])
    for j in range(D + 1): coef[i][j] = ci[j]
nz = [(i, j) for i in range(D + 1) for j in range(D + 1) if coef[i][j]]
tP0 = sum(1 for T in fam.T if T == P0); tP1 = sum(1 for T in fam.T if T == P1)
minimal = [(i, j) for (i, j) in nz if not any((k <= i and l <= j and (k, l) != (i, j)) for (k, l) in nz)]
print(json.dumps(dict(name=d.get("name"), m=m, x0=x0, x1=x1, t_P0=tP0, t_P1=tP1, minimal_support=minimal,
                      coef_at_tt=bool(coef[tP0][tP1]), lex_min=min(nz) if nz else None)))
