"""Criterion (D0) [CALBET_I.md section 5]: exists x (partner x') and w0 in K = X - {x,x'} such that
the digraph D0 on the hard items (Pi: T = {x,x'}; alpha: x in S, x' in C; beta: x in C, x' in S)
with arcs
   b-arcs: Pi->alpha, beta->Pi labelled {x',u} (any u)
   a-arcs: alpha->beta, alpha->Pi, Pi->beta labelled {x,w0}
is acyclic.  Usage: py crit0.py [limit] -> logs/crit0.jsonl"""
import sys, json, os
from icommon import *
from collections import Counter, defaultdict


def hard_classes(s, items, x, xp):
    cl = []
    for i, (A, B) in enumerate(items):
        if (s.T[i] >> x) & 1:
            cl.append("P")
        elif (A >> x) & 1 and (B >> xp) & 1:
            cl.append("a")
        elif (B >> x) & 1 and (A >> xp) & 1:
            cl.append("b")
        else:
            cl.append("o")
    return cl


def D0_arcs(s, items, x, xp, w0, cl):
    arcs = []
    ex0 = (1 << x) | (1 << w0)
    for (i, j), (W, r) in s.arcs.items():
        ci, cj = cl[i], cl[j]
        if (W >> xp) & 1 and (ci, cj) in (("P", "a"), ("b", "P")):
            arcs.append((i, j))
        elif W == ex0 and (ci, cj) in (("a", "b"), ("a", "P"), ("P", "b")):
            arcs.append((i, j))
    return arcs


def crit0(s, items):
    pm = partner_map(s); good = []
    for x in range(s.N):
        xp = pm[x]; cl = hard_classes(s, items, x, xp)
        for w0 in range(s.N):
            if w0 in (x, xp):
                continue
            if is_acyclic(s.m, D0_arcs(s, items, x, xp, w0, cl)):
                good.append((x, w0))
    return good


if __name__ == "__main__":
    fams = load_sat()
    lim = int(sys.argv[1]) if len(sys.argv) > 1 else len(fams)
    out = open(os.path.join(HERE, "logs", "crit0.jsonl"), "w")
    agg = defaultdict(Counter)
    for name, items, a, b in fams[:lim]:
        s = S(items); g = crit0(s, items)
        agg[(a, b)]["fams"] += 1; agg[(a, b)]["ok"] += bool(g)
        out.write(json.dumps(dict(name=name, a=a, b=b, m=s.m, ngood=len(g), good=g[:10])) + "\n")
    for k in sorted(agg):
        print(k, dict(agg[k]))
