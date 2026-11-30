"""Max family on [N] with a core X0 = [n]: exactly t pairs have U_i != X0, the rest U_i = X0.
Search: for given m, SAT?  Pairs 0..m-t-1 inside X0 (rows lex-sorted), pairs m-t..m-1 outside.
Usage: tout.py a b N t m_start timeout  (descends m until SAT)"""
import sys, json, threading, time, itertools
from pysat.solvers import Solver
from gsat import build, decode
sys.path.insert(0, '..')
from check import check
a, b, N, t, m, tl = map(int, sys.argv[1:7]); n = a + b - 2
while m > t:
    def extra(P, L):
        cl = []
        for i in range(m - t):
            for x in range(n, N): cl.append([L['Z', i, x]])
        for i in range(m - t, m):
            cl.append([L['Z', i, x] for x in range(n)])
        return cl
    t0 = time.time(); P, cl, L = build(a, b, N, m, False, symbreak=True, extra=extra, rowgroups=[list(range(1, m - t)), list(range(m - t, m))])
    # light symmetry: inside pairs 1..m-t-1 ordered by T-mask lex (weak but valid): skip for simplicity
    with Solver(name='cadical195', bootstrap_with=cl) as S:
        tm = threading.Timer(tl, S.interrupt); tm.start(); r = S.solve_limited(expect_interrupt=True); tm.cancel()
        out = dict(a=a, b=b, N=N, t=t, m=m, result={None: 'TIMEOUT', True: 'SAT', False: 'UNSAT'}[r], secs=round(time.time() - t0, 1))
        if r:
            fam = decode(S.get_model(), a, b, N, m, L); out['check'] = check(fam, a, b)[0]
            json.dump(dict(a=a, b=b, family=fam), open(f"data/tout_a{a}_b{b}_N{N}_t{t}_m{m}.json", "w"))
    print(json.dumps(out), flush=True)
    if r is not False: break
    m -= 1
