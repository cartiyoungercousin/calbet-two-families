"""Item 2: Lemma V.  For |X| = n+1, U = X families: random full-support v, random h in the cycle
space, G = h/(v v), own (phi, F) with kernel v and F(phi u, phi w) = G(u,w); literal (G3) matrix.
Check det M_lit = c^m * prod v(r_i)/v(T_i) * det H(h), and Lemma 1 entrywise.
Families: own random (PM and non-PM), own exhaustive (3,4,6) PM, stored sat / n1 counterexamples."""
import random, sys, time, json
from itertools import combinations
from r4lib import *
from gen import graph_random, greedy_family
from itools import *


def lemmaV_check(fam, rng):
    X = fam.X
    v = {x: rnd(rng) for x in X}
    h = random_cycle_space(X, rng)
    assert vertex_sums_zero(X, h)
    G = {}
    for e, val in h.items():
        u, w = sorted(e)
        g = mul(val, inv(mul(v[u], v[w])))
        G[(u, w)] = G[(w, u)] = g
    # G v = 0
    for u in X:
        s = 0
        for w in X:
            s ^= mul(G.get((u, w), 0), v[w])
        assert s == 0
    phi, F, c = phiF_from_Gv(fam, G, v)
    Ml = meet_literal(fam, phi, F)
    # Lemma 1 entrywise
    bad1 = 0
    for i in range(fam.m):
        for j in range(fam.m):
            W = fam.W(i, j) if i != j else fam.T[i]
            if len(W) >= 3:
                exp = 0
            else:
                u, w = sorted(W)
                (r,) = frozenset(X) - (fam.items[i][0] | fam.items[j][1])
                exp = mul(c, mul(G.get((u, w), 0), v[r]))
            bad1 += Ml[i][j] != exp
    lhs = det(Ml)
    pref = 1
    for _ in range(fam.m):
        pref = mul(pref, c)
    for i in range(fam.m):
        (r,) = fam.R[i]
        u, w = sorted(fam.T[i])
        pref = mul(pref, mul(v[r], inv(mul(v[u], v[w]))))
    rhs = mul(pref, det(H_matrix(fam, h)))
    return lhs == rhs, bad1, lhs != 0


def exhaustive_346_pm():
    """all valid (3,4) families on 6 points with T-pairs inside the PM {01,23,45} and U = X."""
    PM = [frozenset((0, 1)), frozenset((2, 3)), frozenset((4, 5))]
    X = list(range(6))
    items = []
    for T in PM:
        for r in X:
            if r in T:
                continue
            rest = [x for x in X if x not in T and x != r]
            for s in rest:
                A = T | {s}
                B = T | (frozenset(rest) - {s})
                items.append((A, B))
    Uset = set(X)
    def bad(W):
        return len(W) == 0 or len(W) == 1 or W in PM
    n = len(items)
    comp = [[not bad(items[i][0] & items[j][1]) and not bad(items[j][0] & items[i][1]) for j in range(n)] for i in range(n)]
    out = []
    def rec(start, cur):
        if cur:
            Ts = set(items[k][0] & items[k][1] for k in cur)
            if len(Ts) == 3:
                out.append([items[k] for k in cur])
        for k in range(start, n):
            if all(comp[k][c] for c in cur):
                rec(k + 1, cur + [k])
    rec(0, [])
    return out


if __name__ == "__main__":
    rng = random.Random(8)
    t0 = time.time()
    res = {}
    def rec(key, r):
        d = res.setdefault(key, {"fams": 0, "detV_ok": 0, "lemma1_bad": 0, "det_nonzero": 0})
        d["fams"] += 1; d["detV_ok"] += r[0]; d["lemma1_bad"] += r[1]; d["det_nonzero"] += r[2]
    fams = exhaustive_346_pm()
    print("exhaustive (3,4,6) PM, U = X families:", len(fams), flush=True)
    for its in fams:
        fam = Fam(its)
        assert valid(fam)
        rec("exh346pm", lemmaV_check(fam, rng))
    print(res, flush=True)
    for (a, b) in [(3, 4), (4, 5), (5, 6), (4, 4), (5, 5), (3, 5), (4, 7)]:
        n = a + b - 2
        N = n + 1
        for rep in range(25 if a < 5 else 12):
            kind = "pm" if N % 2 == 0 and rep % 2 == 0 else "random"
            Tg = graph_random(list(range(N)), rng, kind)
            fam = greedy_family(a, b, N, list(range(N)), Tg, rng, tries=rng.choice([300, 1500]))
            if fam is None or fam.N != N or fam.U != set(range(N)):
                continue
            rec("rand_%d_%d_%s" % (a, b, kind), lemmaV_check(fam, rng))
    print(json.dumps({k: v for k, v in res.items()}), flush=True)
    for nm, fam in load_jsonl("i/data/sat.jsonl", key="family", limit=None)[::200]:
        rec("sat_sample", lemmaV_check(fam, rng))
    d = json.load(open("../d/data/n1_counterexamples.json"))
    lst = d if isinstance(d, list) else d.get("families", list(d.values()))
    for e in lst:
        raw = e.get("family") or e.get("items") if isinstance(e, dict) else e
        try:
            fam = Fam(raw)
        except Exception:
            continue
        if fam.N == fam.n + 1 and fam.U == set(fam.X):
            rec("n1cex", lemmaV_check(fam, rng))
    for k, v in res.items():
        print(k, v)
    print("secs %.0f" % (time.time() - t0))
