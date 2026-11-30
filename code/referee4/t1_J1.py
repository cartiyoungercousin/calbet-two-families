"""Item 1: Lemma J1 (excess-e meet formula with the Pluecker vector of ker phi).
Literal (G3) matrix at a random (phi, F) vs the formula, one global constant."""
import random, sys, time
from itertools import combinations
from r4lib import *
from gen import graph_random, greedy_family


def check_J1(fam, rng):
    n, N = fam.n, fam.N
    X = fam.X
    pos = {x: k for k, x in enumerate(X)}
    phi, F = generic_phiF(fam, rng)
    Ml = meet_literal(fam, phi, F)
    # kernel of phi (n x N)
    Phi = [[phi[x][r] for x in X] for r in range(n)]
    ker = nullspace(Phi, N)
    e = N - n
    if len(ker) != e:
        return None
    # pluecker of kernel: pi(R) = det of ker basis restricted to coordinates R
    def pi(R):
        R = sorted(R)
        return det([[ker[k][pos[r]] for r in R] for k in range(e)])
    # Gram G(u,w) = F(phi u, phi w)
    def G(u, w):
        s = 0
        for r in range(n):
            if phi[u][r]:
                t = 0
                for c in range(n):
                    t ^= mul(F[r][c], phi[w][c])
                s ^= mul(phi[u][r], t)
        return s
    Gc = {}
    def g2(Q):
        Q = frozenset(Q)
        if Q not in Gc:
            u, w = sorted(Q)
            Gc[Q] = G(u, w)
        return Gc[Q]
    Xs = frozenset(X)
    m = fam.m
    Mf = [[0] * m for _ in range(m)]
    kinds = {"pair": 0, "single": 0, "big": 0, "diag": 0}
    for i in range(m):
        A = fam.items[i][0]
        for j in range(m):
            B = fam.items[j][1]
            W = A & B
            if i == j:
                Mf[i][j] = mul(g2(fam.T[i]), pi(fam.R[i])); kinds["diag"] += 1
            elif len(W) >= 3:
                Mf[i][j] = 0; kinds["big"] += 1
            elif len(W) == 2:
                Mf[i][j] = mul(g2(W), pi(Xs - (A | B))); kinds["pair"] += 1
            elif len(W) == 1:
                (w,) = W
                assert w not in fam.U
                s = 0
                for z in A - W:
                    s ^= mul(g2((w, z)), pi(Xs - ((A - {w, z}) | B)))
                Mf[i][j] = s; kinds["single"] += 1
            else:
                raise AssertionError("empty label in valid family")
    c = None
    for i in range(m):
        for j in range(m):
            if Mf[i][j]:
                c = mul(Ml[i][j], inv(Mf[i][j]))
                break
        if c is not None:
            break
    if not c:
        return False, kinds
    bad = sum(1 for i in range(m) for j in range(m) if Ml[i][j] != mul(c, Mf[i][j]))
    return bad == 0, kinds


def converse(rng, n, e, trials=20):
    """every (G,V0) with G alternating, G V0 = 0 arises: build phi with kernel V0 and F with
    F(phi u, phi w) = G(u,w); assert."""
    N = n + e
    ok = 0
    for _ in range(trials):
        # random V0 basis: identity on last e coords + random on first n
        V0 = []
        for k in range(e):
            v = [rnd(rng) for _ in range(n)] + [1 if t == k else 0 for t in range(e)]
            V0.append(v)
        # phi: e_u -> e_u (u<n); e_{n+k} -> - sum_u V0[k][u] e_u   (so phi(V0)=0)
        phi = {u: [1 if r == u else 0 for r in range(n)] for u in range(n)}
        for k in range(e):
            phi[n + k] = [V0[k][r] for r in range(n)]
        # random alternating G on k^X with G V0 = 0: G = phi^T F phi for random F; then check
        F = alt_random(n, rng)
        def Gf(u, w):
            s = 0
            for r in range(n):
                for c in range(n):
                    s ^= mul(phi[u][r], mul(F[r][c], phi[w][c]))
            return s
        Gm = [[Gf(u, w) for w in range(N)] for u in range(N)]
        for v in V0:
            for u in range(N):
                s = 0
                for w in range(N):
                    s ^= mul(Gm[u][w], v[w])
                assert s == 0
        # converse direction: take G0 alternating with G0 V0 = 0 built independently:
        # G0 restricted to first n coords arbitrary alternating H; extend by G0(.,n+k) via V0
        H = alt_random(n, rng)
        G0 = [[0] * N for _ in range(N)]
        for u in range(n):
            for w in range(n):
                G0[u][w] = H[u][w]
        for k in range(e):
            for u in range(n):
                s = 0
                for w in range(n):
                    s ^= mul(H[u][w], V0[k][w])
                G0[u][n + k] = G0[n + k][u] = s
        for k in range(e):
            for l in range(e):
                s = 0
                for u in range(n):
                    for w in range(n):
                        s ^= mul(V0[k][u], mul(H[u][w], V0[l][w]))
                G0[n + k][n + l] = s if k != l else 0
                if k == l:
                    assert s == 0  # alternating
        # F := H on k^n (basis e_u), check F(phi u, phi w) = G0(u,w)
        good = True
        for u in range(N):
            for w in range(N):
                s = 0
                for r in range(n):
                    for c in range(n):
                        s ^= mul(phi[u][r], mul(H[r][c], phi[w][c]))
                if s != G0[u][w]:
                    good = False
        ok += good
    return ok


if __name__ == "__main__":
    rng = random.Random(41)
    t0 = time.time()
    tot = Counter = 0
    res = {"ok": 0, "fail": 0, "skip": 0}
    kinds_tot = {}
    # random families, e = 1..3, |U| various (incl. U = X)
    cfg = [(3, 3, 1), (3, 4, 2), (4, 4, 2), (4, 4, 3), (4, 5, 2), (5, 5, 2), (5, 5, 3), (3, 5, 3)]
    for (a, b, e) in cfg:
        n = a + b - 2
        N = n + e
        for rep in range(25):
            usz = rng.choice([max(2, n - 2), n, n + 1, N]) if N >= 2 else N
            usz = min(usz, N)
            U = rng.sample(range(N), usz)
            Tg = graph_random(U, rng, rng.choice(["random", "pm"]))
            fam = greedy_family(a, b, N, U, Tg, rng, tries=600)
            if fam is None or fam.m < 2 or fam.N != N:
                res["skip"] += 1
                continue
            r = check_J1(fam, rng)
            if r is None:
                res["skip"] += 1
                continue
            okk, kinds = r
            res["ok" if okk else "fail"] += 1
            for k, v in kinds.items():
                kinds_tot[k] = kinds_tot.get(k, 0) + v
    print("random families:", res, "entries by kind:", kinds_tot)
    # stored cores
    res2 = {"ok": 0, "fail": 0}
    k2 = {}
    for tag, nm, fam in load_cores():
        if len(fam.items) > 40:
            pass
        r = check_J1(fam, rng)
        res2["ok" if r and r[0] else "fail"] += 1
        for k, v in r[1].items():
            k2[k] = k2.get(k, 0) + v
    print("248 core entries:", res2, "entries by kind:", k2)
    print("converse (n,e)=(5,2):", converse(rng, 5, 2, 10), "/10; (6,3):", converse(rng, 6, 3, 5), "/5")
    print("secs %.0f" % (time.time() - t0))
