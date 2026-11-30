"""Near-extremal families with large excess |X| - n >= 2 (agent E stress set).
Start from the tight example minus r random items, greedily add items that use the new points
(referee rfam.perturbed_extremal), then try to delete items lying inside [n] and regrow to push
more items onto new points.  Keeps families with |X| >= n+2.
Usage: py gen_near.py a b N seed seconds out.jsonl"""
import sys, json, random, time
from ecommon import *
from rfam import perturbed_extremal, can_add


def regrow(rng, a, b, N, items, tries):
    Ts = {A & B for A, B in items}; U = 0
    for t in Ts: U |= t
    n = a + b - 2; seen = set(items)
    for _ in range(tries):
        new = rng.randrange(n, N)
        Y = [new] + rng.sample([x for x in range(N) if x != new], n - 1); rng.shuffle(Y)
        it = (bits(Y[:a]), bits(Y[:2] + Y[a:]))
        if it in seen: continue
        if can_add(items, Ts, U, it):
            items.append(it); seen.add(it); Ts.add(it[0] & it[1]); U |= it[0] & it[1]
    return items


def main():
    a, b, N, seed, secs = map(int, sys.argv[1:6]); out = sys.argv[6]
    rng = random.Random(seed); n = a + b - 2; t0 = time.time(); kept = 0
    with open(out, "a") as fo:
        while time.time() - t0 < secs:
            F = perturbed_extremal(rng, a, b, N, rng.choice([4, 8, 12, 20]))
            items = list(F.items)
            for _ in range(10):
                inside = [k for k, (A, B) in enumerate(items) if (A | B) >> n == 0]
                if not inside: break
                drop = set(rng.sample(inside, min(len(inside), rng.choice([1, 2, 4]))))
                cand = regrow(rng, a, b, N, [it for k, it in enumerate(items) if k not in drop], 3000)
                if len(cand) >= len(items): items = cand
            Fm = Fam(items)
            assert rfam.valid(Fm)
            if pc(Fm.X()) >= n + 2:
                kept += 1
                fo.write(json.dumps(dict(a=a, b=b, N=N, m=len(items), f=f_bound(a, b), X=pc(Fm.X()), U=pc(Fm.U()),
                                         outside=sum(1 for A, B in items if (A | B) >> n),
                                         family=[[elems(A), elems(B)] for A, B in items])) + "\n"); fo.flush()
    print(json.dumps(dict(a=a, b=b, N=N, kept=kept)))

main()
