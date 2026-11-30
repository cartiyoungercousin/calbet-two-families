"""Theorem C with E = star(x) - {x,s} + {x',s} ('swapped star') or star(x) + {x',s}.
Every T-edge lies on a cycle of T + E (triangles x-u-u', 4-cycle x-s'-s-x').  Count families for
which some (x, s) gives an acyclic E-labelled digraph."""
import sys, random, json, os
from icommon import *
from collections import Counter, defaultdict


def E_swap(s, x, sp, keep):
    pm = partner_map(s); xp = pm[x]
    E = [(1 << x) | (1 << u) for u in range(s.N) if u not in (x, xp) and (keep or u != sp)]
    E.append((1 << xp) | (1 << sp))
    return E


def acyc(s, E):
    return is_acyclic(s.m, [ij for e in E for ij in s.lab.get(e, [])])


if __name__ == "__main__":
    fams = load_sat()
    lim = int(sys.argv[1]) if len(sys.argv) > 1 else len(fams)
    rng = random.Random(0); rng.shuffle(fams)
    agg = defaultdict(Counter)
    for name, items, a, b in fams[:lim]:
        s = S(items); pm = partner_map(s); k = (a, b)
        nsw = nkp = 0
        for x in range(s.N):
            for sp in range(s.N):
                if sp in (x, pm[x]):
                    continue
                nsw += acyc(s, E_swap(s, x, sp, False)); nkp += acyc(s, E_swap(s, x, sp, True))
        agg[k]["fams"] += 1; agg[k]["swap"] += nsw > 0; agg[k]["keep"] += nkp > 0
    for k in sorted(agg):
        print(k, dict(agg[k]))
