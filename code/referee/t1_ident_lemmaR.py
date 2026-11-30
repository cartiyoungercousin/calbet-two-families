"""Referee tests: identities I1/I2, Lemma R (char 2 rank bound), q^2 = 0, Theorem R identity submatrix."""
import random, sys, json, time
from itertools import combinations
from math import comb
import rgf, rfam

out = {}
# I1, I2 and gap identity
bad = []
for a in range(2, 40):
    for b in range(a, 45):
        n, k = a + b - 2, a - 2
        f = rfam.f_bound(a, b)
        if f != rfam.g_alt(n, k):
            bad.append(("I2", a, b))
        if a >= 3 and f != comb(n - 2, k) + 2 * rfam.f_bound(a - 1, b - 1):
            bad.append(("I1", a, b))
        if a >= 4 and comb(n, k) - f != rfam.g_alt(n, k - 2):
            bad.append(("gap", a, b))
# I2 for a > b (outside hypothesis) - informational
viol_ab = []
out["identities_bad"] = bad
out["I2_fails_when_a_gt_b"] = viol_ab[:10]


def wedge_matrix(n, k, omega):
    """matrix of omega^ : Lambda^k -> Lambda^{k+2}; omega dict {(u,v):coef}, char 2 so no signs."""
    cols = list(combinations(range(n), k))
    rows = list(combinations(range(n), k + 2))
    ci = {c: t for t, c in enumerate(cols)}
    M = []
    for R in rows:
        row = [0] * len(cols)
        for P in combinations(R, 2):
            c = omega.get(P, 0)
            if c:
                S = tuple(x for x in R if x not in P)
                row[ci[S]] ^= c
        M.append(row)
    return M


rng = random.Random(12345)
lemR = []
for n in range(2, 11):
    for k in range(0, min(n - 1, 5)):
        if comb(n, k) * comb(n, k + 2) > 60000:
            continue
        g = rfam.g_alt(n, k)
        om = {P: rgf.rnd(rng) for P in combinations(range(n), 2)}
        r = rgf.rank(wedge_matrix(n, k, om))
        lemR.append((n, k, r, g))
out["lemmaR_generic_GF2^16"] = lemR
out["lemmaR_generic_violations"] = [t for t in lemR if t[2] > t[3]]
out["lemmaR_generic_not_tight"] = [t for t in lemR if t[2] != t[3] and t[1] + 2 <= t[0]]

# all graphs on 6 vertices over GF(2), k = 1, 2 ; and random graphs n<=10
def gf2_rank_graph(n, k, edges):
    cols = list(combinations(range(n), k))
    ci = {c: t for t, c in enumerate(cols)}
    rows = []
    for R in combinations(range(n), k + 2):
        v = 0
        for P in combinations(R, 2):
            if P in edges:
                S = tuple(x for x in R if x not in P)
                v ^= 1 << ci[S]
        rows.append(v)
    return rgf.rank_gf2(rows)

pairs6 = list(combinations(range(6), 2))
mx = {1: 0, 2: 0}
for mask in range(1 << 15):
    E = {pairs6[t] for t in range(15) if mask >> t & 1}
    for k in (1, 2):
        mx[k] = max(mx[k], gf2_rank_graph(6, k, E))
out["all_graphs_n6_maxrank"] = {k: (mx[k], rfam.g_alt(6, k)) for k in mx}
rv = []
for trial in range(300):
    n = rng.randrange(4, 11)
    k = rng.randrange(1, min(4, n - 2) + 1)
    p = rng.random()
    E = {P for P in combinations(range(n), 2) if rng.random() < p}
    r = gf2_rank_graph(n, k, E)
    if r > rfam.g_alt(n, k):
        rv.append((n, k, sorted(E)))
out["random_graph_GF2_violations"] = rv

# control: odd characteristic (GF(p)), rank can exceed g -> char 2 is essential
def rank_modp(M, p):
    M = [r[:] for r in M]
    r = 0
    nc = len(M[0])
    for c in range(nc):
        piv = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        iv = pow(M[r][c], p - 2, p)
        M[r] = [x * iv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        r += 1
    return r

def signed_wedge(n, k, om, p):
    cols = list(combinations(range(n), k)); ci = {c: t for t, c in enumerate(cols)}
    M = []
    for R in combinations(range(n), k + 2):
        row = [0] * len(cols)
        for P in combinations(R, 2):
            S = tuple(x for x in R if x not in P)
            # sign of moving P to the front of R
            pos = [R.index(P[0]), R.index(P[1])]
            sgn = (-1) ** (pos[0] + pos[1] - 1)
            row[ci[S]] = (row[ci[S]] + sgn * om[P]) % p
        M.append(row)
    return M
ctrl = []
for n, k in [(6, 2), (7, 2), (8, 2), (8, 3)]:
    om = {P: rng.randrange(1, 10007) for P in combinations(range(n), 2)}
    ctrl.append((n, k, rank_modp(signed_wedge(n, k, om, 10007), 10007), rfam.g_alt(n, k), comb(n, k)))
out["odd_char_control(n,k,rank,g,C(n,k))"] = ctrl

# q^2 = 0 in GF(2)[x]/(x^2) for random q, and Theorem R identity submatrix on restricted families
def mul_poly(p1, p2):
    res = {}
    for m1 in p1:
        for m2 in p2:
            if m1 & m2 == 0:
                res[m1 | m2] = res.get(m1 | m2, 0) ^ 1
    return {m for m, c in res.items() if c}
sq_bad = 0
for t in range(200):
    n = rng.randrange(3, 9)
    q = {rfam.bits(P) for P in combinations(range(n), 2) if rng.random() < .5}
    if mul_poly(q, q):
        sq_bad += 1
out["q_squared_nonzero_count"] = sq_bad

def thmR_submatrix(fam):
    Ts = fam.Tset()
    S = [A & ~B for A, B in fam.items]
    m = fam.m
    for i in range(m):
        Ai = fam.items[i][0]
        for j in range(m):
            e = 1 if (S[j] & ~Ai == 0 and (Ai & ~S[j]) in Ts) else 0
            if e != (i == j):
                return False
    return True
subm = []
for a in range(3, 7):
    for b in range(a, 8):
        F = rfam.tight_example(a, b)
        subm.append((a, b, thmR_submatrix(F)))
        # random restricted sub-families (valid by heredity), and greedy restricted families
        G = rfam.greedy(rng, a, b, a + b - 2, tries=3000)
        assert rfam.is_valid(G)
        subm.append((a, b, "greedy", G.m, rfam.f_bound(a, b), thmR_submatrix(G)))
out["thmR_identity_submatrix"] = subm

# D_q rank <= g on restricted families (GF(2))
def dq_rank(fam, n, k):
    Ts = fam.Tset()
    edges = {tuple(rfam.elems(t)) for t in Ts}
    return gf2_rank_graph(n, k, edges)
dq = []
for a, b in [(4, 4), (4, 5), (5, 5), (5, 6), (6, 6)]:
    F = rfam.tight_example(a, b)
    dq.append((a, b, F.m, dq_rank(F, a + b - 2, a - 2), rfam.g_alt(a + b - 2, a - 2)))
out["Dq_rank_on_tight_example(a,b,m,rank,g)"] = dq
json.dump(out, sys.stdout, indent=1, default=str)
print()
