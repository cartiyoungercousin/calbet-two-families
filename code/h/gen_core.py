"""Agent H: adversarial excess cores.  Perturbed tight example (tight example on [n] minus r items,
greedy regrowth on N = n + e points), keep it if it is a top-level core (F's definition), then grow it
on the same ground set (monotonicity lemma keeps it a core) and re-check.
Usage: py gen_core.py OUT.jsonl a b N SECONDS GROW_SECONDS NPROC"""
import os, sys, json, time, random
HH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HH, "..", "f"))
from fcommon import *
from rfam import perturbed_extremal
from corecheck import is_core
from extend import Grower


def job(args):
    a, b, N, seed, secs, gsecs = args
    rng = random.Random(seed); t0 = time.time(); found = []; tried = cores = 0
    n = a + b - 2
    while time.time() - t0 < secs:
        F = perturbed_extremal(rng, a, b, N, rng.choice([2, 4, 8, 12, 20, 30]))
        items = list(F.items); tried += 1
        if pc(X_of(items)) < n + 2: continue
        ok, why = is_core(items, a, b)
        if not ok: continue
        cores += 1
        g = Grower(items, a, b, rng); big = g.run(gsecs)
        ok2, why2 = is_core(big, a, b)
        assert ok2, why2
        found.append(dict(a=a, b=b, N=N, seed=seed, name="gen_%d_%d_%d_s%d_%d" % (a, b, N, seed, cores),
                          m0=len(items), m=len(big), n=n, X=pc(X_of(big)), U=pc(U_of(big)), f=f_bound(a, b),
                          items=[[elems(A), elems(B)] for A, B in big]))
    return found


if __name__ == "__main__":
    from multiprocessing import Pool
    out = sys.argv[1]; a, b, N = map(int, sys.argv[2:5]); secs, gsecs = float(sys.argv[5]), float(sys.argv[6])
    npr = int(sys.argv[7])
    seed0 = int(os.environ.get('SEED0', '0'))
    jobs = [(a, b, N, seed0 + s, secs, gsecs) for s in range(npr)]
    with Pool(npr) as P, open(out, "a") as fo:
        for rs in P.imap_unordered(job, jobs):
            for r in rs:
                fo.write(json.dumps(r) + "\n"); fo.flush()
            print(len(rs), "cores; largest m:", sorted(r["m"] for r in rs)[-10:], flush=True)
