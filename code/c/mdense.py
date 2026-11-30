"""Adversarial search against Lemma N (meet form M of (G3)).
SAT: valid families of m pairs on [N] whose M-support is as dense as possible:
|A_i & B_j| <= 2 for ALL i != j (every entry of M is generically nonzero).
Each solution's generic rank of M (random phi, F over GF(2^16), max of 3 seeds) is computed; a
rank-deficient VALID family would refute Lemma N (not the conjecture).  Also reports the rank of
the (S,C) form M' for comparison.
Usage: py mdense.py a b N m count [timeout_per_solve]"""
import sys, os, json, time, threading
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path[:0] = [os.path.join(ROOT, "b"), ROOT]
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
from gsat import build, decode
from check import check
from meettest import meet_matrix
from sctest import Mprime
from gf import rank

a, b, N, m, count = map(int, sys.argv[1:6]); tl = float(sys.argv[6]) if len(sys.argv) > 6 else 60
def extra(P, L):
    cl = []
    for i in range(m):
        for j in range(m):
            if i == j: continue
            w = [P.id(('w', i, j, x)) for x in range(N)]
            cl += CardEnc.atmost(lits=w, bound=2, vpool=P, encoding=EncType.seqcounter).clauses
    return cl
P, cl, L = build(a, b, N, m, norestrict=True, symbreak=True, extra=extra)
out = []
with Solver(name='cadical195', bootstrap_with=cl) as S:
    for it in range(count):
        tm = threading.Timer(tl, S.interrupt); tm.start(); r = S.solve_limited(expect_interrupt=True); tm.cancel()
        if not r:
            print(json.dumps(dict(it=it, result={None: 'TIMEOUT', False: 'UNSAT'}[r])), flush=True); break
        model = S.get_model(); fam = decode(model, a, b, N, m, L)
        ok = check(fam, a, b)[0]
        rk = max(rank(meet_matrix(fam, a, b, seed=s)) for s in range(3))
        rk2 = max(rank(Mprime(fam, a, b, 'gen', s)) for s in range(2))
        used = len(set().union(*[set(A) | set(B) for A, B in fam]))
        rec = dict(it=it, valid=ok, m=m, used=used, rankM=rk, rankMprime=rk2)
        print(json.dumps(rec), flush=True)
        out.append(dict(family=fam, **rec))
        # block this labelling
        S.add_clause([-L[k, i, x] for i in range(m) for x in range(N) for k in 'SCT' if L[k, i, x] in set(model)])
json.dump(dict(a=a, b=b, N=N, families=out), open(os.path.join(HERE, "data", f"mdense_a{a}_b{b}_N{N}_m{m}.json"), "w"))
