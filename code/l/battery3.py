"""Agent L: adversarial search against Theorem L2 (block-kill certificate) on NON-PM T-graphs.
Minimise the number of n-sets K certified by block-kill; log every family with none, together with
its generic det M (exact evaluation; nonzero = proof of m <= f).
usage: battery3.py a b e tgraph seed seconds out.jsonl"""
import sys, time, random, json, warnings
warnings.filterwarnings("ignore")
from llib import *
from gen_l import *
from cert2p import blockkill


def score(fam, rng):
    return [O for K, O in nsets(fam) if blockkill(fam, K, rng, orders=3)[0]]


def comps_sizes(fam):
    return [len(c) for c in tgraph_info(fam)[1]]


def main():
    a, b, e = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    kind, seed, secs, out = sys.argv[4], int(sys.argv[5]), float(sys.argv[6]), sys.argv[7]
    rng = random.Random(seed); N = a + b - 2 + e; t0 = time.time()
    fh = open(out, "a")
    while time.time() - t0 < secs:
        edges = tgraph_edges(N, kind, rng)
        cands = Cands(a, b, N, edges)
        items = greedy_family(a, b, N, rng, cands=cands)
        fam = Fam(items)
        if fam.N != N or pc(fam.U) != N or max(comps_sizes(fam)) < 3:
            continue
        good = score(fam, rng); best = (len(good), -fam.m); stall = 0
        while time.time() - t0 < secs and stall < 25 and best[0] > 0:
            keep = rng.sample(items, max(1, len(items) - rng.randint(1, 4)))
            if len({A & B for A, B in keep}) < len(set(edges)):
                stall += 1; continue
            new, _ = grow(cands, keep, rng); f2 = Fam(new)
            if f2.N != N:
                stall += 1; continue
            g2 = score(f2, rng); sc = (len(g2), -f2.m)
            if sc <= best:
                stall = 0 if sc < best else stall + 1
                items, fam, good, best = new, f2, g2, sc
            else:
                stall += 1
        assert valid(items)
        gd = generic_det(fam, rng, tries=3)
        rec = {"a": a, "b": b, "e": e, "N": N, "m": fam.m, "f": f_ab(a, b), "tgraph": kind,
               "T": [el(P) for P in fam.Tset], "comps": comps_sizes(fam), "bk_good": [list(o) for o in good],
               "generic_nonzero": gd != 0, "p6": p6_pair(items) is not None, "seed": seed,
               "items": [[el(A), el(B)] for A, B in items]}
        fh.write(json.dumps(rec) + "\n"); fh.flush()
        print("m", fam.m, "comps", rec["comps"], "bk_good", len(good), "generic", gd != 0, round(time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
