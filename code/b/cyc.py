"""SAT search for a valid family whose projected-matrix support digraph has a directed cycle
0 -> 1 -> ... -> L-1 -> 0  (i -> j iff exists k: T_k, S_j, C_i pairwise disjoint).
Then the generic rank of M is computed.  Usage: cyc.py a b N m L [timeout]"""
import sys, json, threading, time
from pysat.solvers import Solver
from gsat import build, decode
from projrank import proj_rank
from support import digraph, acyclic
sys.path.insert(0, '..')
from check import check
a, b, N, m, L = map(int, sys.argv[1:6]); tl = float(sys.argv[6]) if len(sys.argv) > 6 else 120
def extra(P, Lab):
    cl = []
    for r in range(L):
        i, j = r, (r + 1) % L
        for x in range(N):  # S_j & C_i = {}
            cl.append([-Lab['S', j, x], -Lab['C', i, x]])
        ks = []
        for k in range(m):
            o = P.id(('arc', i, j, k)); ks.append(o)
            for x in range(N):
                cl.append([-o, -Lab['T', k, x], -Lab['S', j, x]]); cl.append([-o, -Lab['T', k, x], -Lab['C', i, x]])
        cl.append(ks)
    return cl
t0 = time.time(); P, cl, Lab = build(a, b, N, m, False, symbreak=False, extra=extra)
with Solver(name='cadical195', bootstrap_with=cl) as S:
    tm = threading.Timer(tl, S.interrupt); tm.start(); r = S.solve_limited(expect_interrupt=True); tm.cancel()
    out = dict(a=a, b=b, N=N, m=m, L=L, result={None: 'TIMEOUT', True: 'SAT', False: 'UNSAT'}[r], secs=round(time.time() - t0, 1))
    if r:
        fam = decode(S.get_model(), a, b, N, m, Lab); out['check'] = check(fam, a, b)[0]
        adj = digraph(fam); out['arcs'] = sum(map(len, adj.values())); out['acyclic'] = acyclic(adj)
        out['rank'] = proj_rank(fam, a, b, 2)
        json.dump(dict(a=a, b=b, family=fam), open(f"data/cyc_a{a}_b{b}_N{N}_m{m}_L{L}.json", "w"))
print(json.dumps(out), flush=True)
