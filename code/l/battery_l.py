"""Agent L: adversarial regime-beta battery.

Hill-climb over maximal (saturated) valid families with a prescribed T-graph covering X (U = X),
minimising the number of n-sets K whose fixed-base specialisation N_K (phi = [I|P], F supported on
T_K; Lemma N1 form) is nonzero.  Every family reached is certified by a generic evaluation
det M != 0 (an exact nonzero value over GF(2^16) is a proof of m <= f by Theorem R).

usage: battery_l.py a b e tgraph seed seconds out.jsonl
"""
import sys, time, random, json, warnings
warnings.filterwarnings("ignore")
from llib import *
from gen_l import *


def score(fam, rng, tries=2):
    good = []
    for K, O in nsets(fam):
        if NK_det(fam, K, rng, tries=tries) != 0:
            good.append(O)
    return good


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
        good = score(fam, rng)
        best = (len(good), -fam.m)
        stall = 0
        restarts += 1
        while time.time() - t0 < secs and stall < 60 and best[0] > 0:
            r = rng.randint(1, 4)
            keep = rng.sample(items, max(1, len(items) - r))
            # make sure every edge is still used (U = X)
            used = {A & B for A, B in keep}
            if len(used) < len(set(edges)):
                stall += 1
                continue
            new, _ = grow(cands, keep, rng)
            f2 = Fam(new)
            if f2.N != N:
                stall += 1
                continue
            g2 = score(f2, rng)
            sc = (len(g2), -f2.m)
            if sc <= best:
                if sc < best:
                    stall = 0
                else:
                    stall += 1
                items, fam, good, best = new, f2, g2, sc
            else:
                stall += 1
        assert valid(items)
        gd = generic_det(fam, rng, tries=3)
        rec = {"a": a, "b": b, "e": e, "N": N, "m": fam.m, "f": f_ab(a, b), "tgraph": kind,
               "T": [el(P) for P in fam.Tset], "goodK": len(good), "nK": sum(1 for _ in nsets(fam)),
               "goodO": [list(o) for o in good[:20]], "generic_nonzero": gd != 0,
               "p6": p6_pair(items) is not None, "seed": seed, "restart": restarts,
               "items": [[el(A), el(B)] for A, B in items]}
        fh.write(json.dumps(rec) + "\n"); fh.flush()
        print("restart", restarts, "m", fam.m, "goodK", len(good), "generic", gd != 0,
              "p6", rec["p6"], round(time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
