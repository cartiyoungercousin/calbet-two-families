"""Conjecture S on the fresh saturated families: search (random order, early exit) for a perfect
matching mu disjoint from T with acyclic mu-labelled arcs.  logs/conjS_new.jsonl"""
import json, os, random, sys
import icommon
from icommon import *
icommon.SAT = os.path.join(IHERE, "data", "new_sat.jsonl")
out = open(os.path.join(IHERE, "logs", "conjS_new.jsonl"), "w")
rng = random.Random(1)
from collections import Counter
c = Counter()


def search(s):
    def rec(free, cur):
        if not free:
            yield list(cur); return
        u = (free & -free).bit_length() - 1
        rest = free & ~(1 << u)
        ws = elems(rest); rng.shuffle(ws)
        for w in ws:
            e = (1 << u) | (1 << w)
            if e in s.Ts:
                continue
            cur.append(e)
            # prune: partial mu already cyclic -> skip
            if is_acyclic(s.m, [ij for f in cur for ij in s.lab.get(f, [])]):
                yield from rec(rest & ~(1 << w), cur)
            cur.pop()
    for mu in rec(s.X, []):
        return mu
    return None


for name, items, a, b in icommon.load_sat():
    s = S(items); mu = search(s)
    c[(a, b, mu is not None)] += 1
    out.write(json.dumps(dict(name=name, a=a, b=b, m=s.m, mu=[elems(e) for e in mu] if mu else None)) + "\n"); out.flush()
print(sorted(c.items()))
