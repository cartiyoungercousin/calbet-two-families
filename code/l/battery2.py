"""Agent L: adversarial battery, sharper objective.

Minimise the number of *iso-free* n-sets K (no point of K has all its T-neighbours outside K) whose
fixed-base specialisation N_K is nonzero.  For a perfect-matching T-graph and e = 2 these are exactly
the pair-outs K = X - P (P in T).  Families where some iso-free K fails are logged as 'isofail'.
Every family reached is certified by a generic evaluation det M != 0 (exact, GF(2^16)).

usage: battery2.py a b e tgraph seed seconds out.jsonl
"""
import sys, time, random, json, warnings
warnings.filterwarnings("ignore")
from llib import *
from gen_l import *


def isofree(fam, K):
    """no U-point of K has all its T-neighbours outside K (non-U points are ignored: t_u = 0)."""
    for u in el(K & fam.U):
        nb = 0
        for P in fam.Tset:
            if (P >> u) & 1:
                w = P & ~(1 << u)
                if w & K:
                    nb += 1
        if nb == 0:
            return False
    return True


def score(fam, rng, tries=2):
    good, bad = [], []
    for K, O in nsets(fam):
        if not isofree(fam, K):
            continue
        if NK_det(fam, K, rng, tries=tries) != 0:
            good.append(O)
        else:
            bad.append(O)
    return good, bad


def rec_of(fam, items, a, b, e, kind, good, bad, gd, seed, tag):
    return {"tag": tag, "a": a, "b": b, "e": e, "N": fam.N, "m": fam.m, "f": f_ab(a, b), "tgraph": kind,
            "T": [el(P) for P in fam.Tset], "iso_free_good": [list(o) for o in good],
            "iso_free_bad": [list(o) for o in bad], "generic_nonzero": gd != 0,
            "p6": p6_pair(items) is not None, "seed": seed,
            "items": [[el(A), el(B)] for A, B in items]}


def main():
    a, b, e = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    kind, seed, secs, out = sys.argv[4], int(sys.argv[5]), float(sys.argv[6]), sys.argv[7]
    rng = random.Random(seed)
    N = a + b - 2 + e
    t0 = time.time()
    fh = open(out, "a")
    restarts = 0
    while time.time() - t0 < secs:
        edges = tgraph_edges(N, kind, rng)
        cands = Cands(a, b, N, edges)
        items = greedy_family(a, b, N, rng, cands=cands)
        fam = Fam(items)
        if fam.N != N or pc(fam.U) != N:
            continue
        good, bad = score(fam, rng)
        if not good and not bad:
            continue
        best = (len(good), -fam.m)
        stall = 0
        restarts += 1
        seen_bad = set()
        while time.time() - t0 < secs and stall < 80 and best[0] > 0:
            r = rng.randint(1, 5)
            keep = rng.sample(items, max(1, len(items) - r))
            if len({A & B for A, B in keep}) < len(set(edges)):
                stall += 1; continue
            new, _ = grow(cands, keep, rng)
            f2 = Fam(new)
            if f2.N != N:
                stall += 1; continue
            g2, b2 = score(f2, rng)
            if not g2 and not b2:
                stall += 1; continue
            if b2:
                key = tuple(sorted(new))
                if key not in seen_bad:
                    seen_bad.add(key)
                    gd = generic_det(f2, rng, tries=3)
                    fh.write(json.dumps(rec_of(f2, new, a, b, e, kind, g2, b2, gd, seed, "isofail")) + "\n"); fh.flush()
                    print("  isofail m", f2.m, "good", len(g2), "bad", len(b2), "generic", gd != 0, flush=True)
            sc = (len(g2), -f2.m)
            if sc <= best:
                stall = 0 if sc < best else stall + 1
                items, fam, good, bad, best = new, f2, g2, b2, sc
            else:
                stall += 1
        assert valid(items)
        gd = generic_det(fam, rng, tries=3)
        fh.write(json.dumps(rec_of(fam, items, a, b, e, kind, good, bad, gd, seed, "final")) + "\n"); fh.flush()
        print("restart", restarts, "m", fam.m, "isofree good", len(good), "bad", len(bad), "generic", gd != 0,
              "p6", p6_pair(items) is not None, round(time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
