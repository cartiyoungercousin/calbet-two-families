"""Agent H: adversarial growth of excess cores.  Monotonicity lemma (CALBET_H.md §1): a valid
superfamily, on the SAME ground set, of a core is again a core.  So we grow each stored excess core
by local search (add compatible items; when stuck, drop a few non-core items and regrow), keep the
largest family, then re-check (literal referee validity; F's top-level core test).
Usage: py extend.py OUT.jsonl SECONDS_PER_CORE [MAXCORES]"""
import os, sys, json, time, random
import numpy as np
from itertools import combinations
HH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HH, "..", "f"))
from fcommon import *


def candidates(Xl, a, b):
    out = []
    for T in combinations(Xl, 2):
        rest = [x for x in Xl if x not in T]
        for S in combinations(rest, a - 2):
            rest2 = [x for x in rest if x not in S]
            for C in combinations(rest2, b - 2):
                out.append((bits(T + S), bits(T + C)))
    return out


def popc(v):
    v = v.copy(); c = np.zeros_like(v)
    while v.any():
        c += (v & 1); v >>= 1
    return c


class Grower:
    def __init__(self, items, a, b, rng):
        self.a, self.b = a, b
        self.X = X_of(items); self.rng = rng
        cand = candidates(elems(self.X), a, b)
        self.CA = np.array([c[0] for c in cand], dtype=np.int64)
        self.CB = np.array([c[1] for c in cand], dtype=np.int64)
        self.CT = self.CA & self.CB
        self.core = list(items)

    def compatible(self, fam):
        Ts = {A & B for A, B in fam}; U = U_of(fam)
        CA, CB, CT = self.CA, self.CB, self.CT
        ok = np.ones(len(CA), dtype=bool)
        Tarr = np.array(sorted(Ts), dtype=np.int64)
        Uall = U | CT
        for Ai, Bi in fam:
            for W in (CA & Bi, Ai & CB):
                single = (W & (W - 1)) == 0
                bad = (W == 0) | (single & ((W & Uall) != 0)) | np.isin(W, Tarr) | (W == CT)
                ok &= ~bad
        # cross intersections of fam that would fall inside a new T
        s1 = 0; s2 = set()
        for i, (Ai, _) in enumerate(fam):
            for j, (_, Bj) in enumerate(fam):
                if i != j:
                    W = Ai & Bj
                    if pc(W) == 1: s1 |= W
                    elif pc(W) == 2: s2.add(W)
        ok &= (CT & s1) == 0
        if s2:
            ok &= ~np.isin(CT, np.array(sorted(s2), dtype=np.int64))
        # no duplicates
        have = {(A, B) for A, B in fam}
        return ok, have

    def run(self, secs):
        t0 = time.time(); fam = list(self.core); best = list(fam)
        while time.time() - t0 < secs:
            ok, have = self.compatible(fam)
            idx = [k for k in np.nonzero(ok)[0] if (int(self.CA[k]), int(self.CB[k])) not in have]
            if idx:
                k = self.rng.choice(idx)
                fam.append((int(self.CA[k]), int(self.CB[k])))
                if len(fam) > len(best): best = list(fam)
            else:
                extra = fam[len(self.core):]
                r = min(len(extra), self.rng.randint(1, 4))
                self.rng.shuffle(extra)
                fam = self.core + extra[r:]
                if self.rng.random() < 0.05: fam = list(best)
        return best


def one(args):
    name, a, b, items, secs, seed = args
    rng = random.Random(seed)
    g = Grower(items, a, b, rng)
    best = g.run(secs)
    assert rfam.valid(Fam(best)), "invalid"
    return dict(name=name, a=a, b=b, m0=len(items), m=len(best), X=pc(X_of(best)), n=a + b - 2,
                f=f_bound(a, b), items=[[elems(A), elems(B)] for A, B in best])


if __name__ == "__main__":
    from multiprocessing import Pool
    from stats import load_cores
    out, secs = sys.argv[1], float(sys.argv[2])
    lim = int(sys.argv[3]) if len(sys.argv) > 3 else None
    cs = load_cores()
    rs = random.Random(1); rs.shuffle(cs)
    if lim: cs = cs[:lim]
    jobs = [(c["name"], c["a"], c["b"], c["it"], secs, t) for t, c in enumerate(cs)]
    fo = open(out, "w")
    with Pool(6) as P:
        for r in P.imap_unordered(one, jobs):
            fo.write(json.dumps(r) + "\n"); fo.flush()
            print(r["name"][-40:], r["a"], r["b"], "m0", r["m0"], "->", r["m"], "f", r["f"], flush=True)
