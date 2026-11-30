"""Adversarial |X| = n+1, U = X families: T-pairs drawn from a prescribed T-graph pool, chosen to be
as close to a perfect matching as possible (the only case Theorem Q# does not cover):
  pm        : a perfect matching (even N)                       -- Q# must NOT apply
  pm+edge   : perfect matching plus one extra edge (even N)
  pm+P3     : matching on N-3 points plus a path of 3 (odd N)
  pm+tri    : matching on N-3 points plus a triangle (odd N)
  pm+P4     : matching on N-4 points plus a path of 4 (even N)
Random greedy (referee's can_add), kept only if U = X and |X| = n+1; validity re-checked.
Usage: py gen_adv.py a b kind seed seconds out.jsonl"""
import sys, json, random, time
from gcommon import *
import rfam


def pool(kind, N, rng):
    pts = list(range(N)); rng.shuffle(pts); E = []
    if kind == "pm":
        E = [(pts[2 * k], pts[2 * k + 1]) for k in range(N // 2)]
    elif kind == "pm+edge":
        E = [(pts[2 * k], pts[2 * k + 1]) for k in range(N // 2)] + [(pts[1], pts[2])]
    elif kind in ("pm+P3", "pm+tri"):
        E = [(pts[0], pts[1]), (pts[1], pts[2])] + ([(pts[0], pts[2])] if kind == "pm+tri" else [])
        E += [(pts[3 + 2 * k], pts[4 + 2 * k]) for k in range((N - 3) // 2)]
    elif kind == "pm+P4":
        E = [(pts[0], pts[1]), (pts[1], pts[2]), (pts[2], pts[3])]
        E += [(pts[4 + 2 * k], pts[5 + 2 * k]) for k in range((N - 4) // 2)]
    return [bits(e) for e in E]


def gen(a, b, kind, rng, tries):
    n = a + b - 2; N = n + 1
    Tp = pool(kind, N, rng)
    items = []; Ts = set(); U = 0; seen = set()
    for _ in range(tries):
        T = rng.choice(Tp)
        rest = [x for x in range(N) if not (T >> x) & 1]
        rng.shuffle(rest)
        Sx, Cx = rest[:a - 2], rest[a - 2:a - 2 + b - 2]
        it = (T | bits(Sx), T | bits(Cx))
        if it in seen:
            continue
        if rfam.can_add(items, Ts, U, it):
            items.append(it); seen.add(it); Ts.add(T); U |= T
    return items


if __name__ == "__main__":
    a, b = int(sys.argv[1]), int(sys.argv[2]); kind = sys.argv[3]
    seed, secs = int(sys.argv[4]), float(sys.argv[5]); out = sys.argv[6]
    rng = random.Random(seed); t0 = time.time(); kept = 0
    with open(out, "a") as fo:
        while time.time() - t0 < secs:
            items = gen(a, b, kind, rng, rng.choice([300, 1000, 3000]))
            if not items or not is_np1(items):
                continue
            assert rfam.valid(Fam(items))
            kept += 1
            fo.write(json.dumps(dict(a=a, b=b, kind=kind, m=len(items),
                                     family=[[elems(A), elems(B)] for A, B in items])) + "\n")
    print(kind, a, b, "kept", kept)
