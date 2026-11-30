"""Max size of a NON-restricted family on [N]: descend m from start until SAT.
Usage: nrmax.py a b N m_start timeout_per_call"""
import sys, json
from gsat import run
a, b, N, m, tl = map(int, sys.argv[1:6])
while m > 0:
    r = run(a, b, N, m, tl, norestrict=True, out=f"data/nr_a{a}_b{b}_N{N}_m{m}.json")
    print(json.dumps(r), flush=True)
    if r['result'] != 'UNSAT': break
    m -= 1
