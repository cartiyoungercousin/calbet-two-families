"""Agent L round 3: residual violations of the best push-out order on stuck cores, by type, and
whether det M(F*) != 0 (generic, exact) for the best F* (Lemma L9 det level)."""
import sys, json, random, time
from collections import Counter
import numpy as np
from llib import *
from pushchain import push_arrays, search_y
from shift import det_generic_any


def vtypes(items):
    A = np.array([a for a, b in items], dtype=np.int64); B = np.array([b for a, b in items], dtype=np.int64)
    T = A & B
    pcT = np.bitwise_count(T)
    U = np.int64(0)
    for t in T: U |= t
    Tset = np.unique(T[pcT == 2])
    W = A[:, None] & B[None, :]
    pw = np.bitwise_count(W)
    off = ~np.eye(len(A), dtype=bool)
    c = Counter()
    c["T3"] = int((pcT == 3).sum()); c["T1"] = int((pcT == 1).sum())
    c["empty"] = int(((pw == 0) & off).sum())
    c["sing"] = int(((pw == 1) & ((W & ~U) == 0) & off).sum())
    c["Tlabel"] = int((np.isin(W, Tset) & off).sum())
    c["dup"] = len(A) - len(set(zip(A.tolist(), B.tolist())))
    return c


if __name__ == "__main__":
    secs = float(sys.argv[1]); out = open(sys.argv[2], "a"); rng = random.Random(4)
    stuck = set()
    for l in open("logs/pc_cores_excess.jsonl"):
        r = json.loads(l)
        if r["result"].startswith("stuck"): stuck.add(r["line"])
    for k in range(6):
        for l in open("logs/pc_cores_excess_s%d.jsonl" % k):
            r = json.loads(l)
            if r["result"].startswith("stuck"): stuck.add(r["line"])
    lines = [json.loads(l) for l in open("../h/data/cores_excess.jsonl")]
    part, nparts = int(sys.argv[3]), int(sys.argv[4])
    for ln in sorted(stuck):
        if ln % nparts != part: continue
        items = [(bm(A), bm(B)) for A, B in lines[ln]["items"]]
        fam = Fam(items)
        best = None
        for y in fam.X:
            b = search_y(items, y, fam.X, rng, time.time() + secs / len(fam.X))
            if b and (best is None or b[0] < best[0]):
                best = (b[0], y, b[1])
        A = np.array([a for a, b in items], dtype=np.int64); B = np.array([b for a, b in items], dtype=np.int64)
        As, Bs = push_arrays(A, B, best[1], best[2])
        star = [(int(a), int(b)) for a, b in zip(As, Bs)]
        vt = vtypes(star)
        dz = det_generic_any(star, fam.n, rng, tries=3) != 0 if vt["dup"] == 0 else False
        out.write(json.dumps({"line": ln, "viol": best[0], "types": dict(vt), "detFstar_nonzero": dz,
                              "y": best[1], "order": best[2]}) + "\n"); out.flush()
