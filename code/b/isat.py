r"""Item-based SAT model on [N] (all items (S,T,C), |S|=a-2, |T|=2, |C|=b-2, disjoint; exact sizes
are WLOG for N >= n by monotonicity).  x_it = item chosen; u_v (v in some chosen T), e_P (P a chosen T).
Ordered chosen pair (i,j), W = A_i & B_j:
   W inside T_i or T_j (incl. empty)  ->  (-x_i, -x_j)
   W = {v}                           ->  (-x_i, -x_j, -u_v)
   W = {v,w}                         ->  (-x_i, -x_j, -e_vw)
   x_k -> e_{T_k},  x_k -> u_v (v in T_k);  sum x >= m.
Symmetry: lex-leader constraints x >=_lex x∘σ for the adjacent transpositions σ = (p p+1) of S_N.
--norestrict: for every point z, some chosen item uses z  AND  not all chosen items have equal U
   (encoded as: for every n-set X0, some chosen item has U != X0).
Usage: isat.py a b N m [timeout] [--norestrict] [--proof file]"""
import sys, json, time, itertools, threading, os
import numpy as np
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from check import check, f

def items(a, b, N):
    out = []
    for T in itertools.combinations(range(N), 2):
        r = [x for x in range(N) if x not in T]
        for S in itertools.combinations(r, a - 2):
            r2 = [x for x in r if x not in S]
            for C in itertools.combinations(r2, b - 2):
                out.append((sum(1 << p for p in S), sum(1 << p for p in T), sum(1 << p for p in C)))
    return out

def build(a, b, N, m, norestrict, S, sym=True):
    n = a + b - 2
    its = items(a, b, N); M = len(its)
    P = IDPool(start_from=M + 1)
    x = lambda i: i + 1
    Sv = np.array([s for s, t, c in its], dtype=np.int64); Tv = np.array([t for s, t, c in its], dtype=np.int64)
    Cv = np.array([c for s, t, c in its], dtype=np.int64)
    Av = Sv | Tv; Bv = Cv | Tv
    pc = np.array([bin(v).count('1') for v in range(1 << N)], dtype=np.int8)
    u = {v: P.id(('u', v)) for v in range(N)}
    e = {}
    for v, w in itertools.combinations(range(N), 2): e[(1 << v) | (1 << w)] = P.id(('e', v, w))
    ncl = 0
    for k, (s, t, c) in enumerate(its):
        S.add_clause([-x(k), e[t]]); ncl += 1
        for v in range(N):
            if t >> v & 1: S.add_clause([-x(k), u[v]]); ncl += 1
    for i in range(M):
        W = Av[i] & Bv
        small = pc[W] <= 2
        hard = small & (((W & ~Tv[i]) == 0) | ((W & ~Tv) == 0))
        hard[i] = False
        for j in np.nonzero(hard)[0]:
            S.add_clause([-x(i), -x(int(j))]); ncl += 1
        soft = small & ~hard; soft[i] = False
        for j in np.nonzero(soft)[0]:
            w = int(W[j])
            lit = u[w.bit_length() - 1] if pc[w] == 1 else e[w]
            S.add_clause([-x(i), -x(int(j)), -lit]); ncl += 1
    card = CardEnc.atleast(lits=[x(i) for i in range(M)], bound=m, vpool=P, encoding=EncType.seqcounter if m * M < 3e6 else EncType.totalizer)
    for cl in card.clauses: S.add_clause(cl); ncl += 1
    if sym:
        # lex-leader for adjacent transpositions: vector (x_0..x_{M-1}) >=_lex permuted vector
        idx = {it: k for k, it in enumerate(its)}
        for p in range(N - 1):
            def sw(v):
                bp, bq = v >> p & 1, v >> (p + 1) & 1
                v &= ~((1 << p) | (1 << (p + 1)))
                return v | (bq << p) | (bp << (p + 1))
            perm = [idx[(sw(s), sw(t), sw(c))] for s, t, c in its]
            eq_prev = None
            for k in range(M):
                j = perm[k]
                if j == k: continue
                # if prefix equal: x_k >= x_j
                S.add_clause(([] if eq_prev is None else [-eq_prev]) + [x(k), -x(j)]); ncl += 1
                eq = P.id(('lq', p, k))
                # eq_prev & x_k == x_j -> eq
                S.add_clause(([] if eq_prev is None else [-eq_prev]) + [x(k), x(j), eq])
                S.add_clause(([] if eq_prev is None else [-eq_prev]) + [-x(k), -x(j), eq]); ncl += 2
                eq_prev = eq
    if norestrict:
        for X0 in itertools.combinations(range(N), n):
            X0m = sum(1 << q for q in X0)
            S.add_clause([x(k) for k, (s, t, c) in enumerate(its) if (s | t | c) != X0m]); ncl += 1
    return its, ncl, P

def run(a, b, N, m, tl, norestrict=False, out=None, solver='cadical195', sym=True):
    t0 = time.time()
    with Solver(name=solver) as S:
        its, ncl, P = build(a, b, N, m, norestrict, S, sym)
        info = dict(a=a, b=b, N=N, m=m, norestrict=norestrict, items=len(its), clauses=ncl, build=round(time.time() - t0, 1))
        tm = threading.Timer(tl, S.interrupt); tm.start(); r = S.solve_limited(expect_interrupt=True); tm.cancel()
        info['result'] = {None: 'TIMEOUT', True: 'SAT', False: 'UNSAT'}[r]; info['secs'] = round(time.time() - t0, 1)
        if r:
            mod = S.get_model()
            ch = [its[k] for k in range(len(its)) if mod[k] > 0]
            fam = [([p for p in range(N) if (s | t) >> p & 1], [p for p in range(N) if (c | t) >> p & 1]) for s, t, c in ch]
            info['size'] = len(fam); info['check'] = check(fam, a, b)[0]; info['f'] = f(a, b)
            info['distinct_U'] = len(set(s | t | c for s, t, c in ch))
            if out: json.dump(dict(a=a, b=b, family=fam), open(out, 'w'))
            if info['check'] and len(fam) > f(a, b): info['COUNTEREXAMPLE'] = True
    return info

if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith('--')]
    out = None
    if '--out' in sys.argv: out = sys.argv[sys.argv.index('--out') + 1]; args.remove(out)
    a, b, N, m = map(int, args[:4]); tl = float(args[4]) if len(args) > 4 else 600
    print(json.dumps(run(a, b, N, m, tl, '--norestrict' in sys.argv, out, sym='--nosym' not in sys.argv)), flush=True)
