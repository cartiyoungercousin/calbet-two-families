r"""Membership SAT search: m pairs on ground set [N] (general, not restricted).
Vars s/t/c[i][x]: x in S_i=A_i\T_i, T_i, C_i=B_i\T_i (pairwise exclusive).
|T_i| = 2, |S_i| <= a-2, |C_i| <= b-2 (padding with fresh private elements is harmless).
For i != j, W = A_i & B_j must satisfy: W has an element outside U = union T_k,
or W has a pair {x,y} that is not inside any T_k, or |W| >= 3.  (<=> W not subset of any T_k.)
Usage: memsat.py a b N m timeout_s"""
import sys, time, json, itertools
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

def build(a, b, N, m):
    P = IDPool(); cl = []
    s = lambda i, x: P.id(('s', i, x)); t = lambda i, x: P.id(('t', i, x)); c = lambda i, x: P.id(('c', i, x))
    A = lambda i, x: P.id(('A', i, x)); B = lambda i, x: P.id(('B', i, x))
    def card(lits, bound, kind):
        enc = {'le': CardEnc.atmost, 'eq': CardEnc.equals, 'ge': CardEnc.atleast}[kind](lits=lits, bound=bound, vpool=P, encoding=EncType.seqcounter)
        cl.extend(enc.clauses)
    for i in range(m):
        for x in range(N):
            cl += [[-s(i, x), -t(i, x)], [-s(i, x), -c(i, x)], [-t(i, x), -c(i, x)]]
            cl += [[-A(i, x), s(i, x), t(i, x)], [A(i, x), -s(i, x)], [A(i, x), -t(i, x)]]
            cl += [[-B(i, x), c(i, x), t(i, x)], [B(i, x), -c(i, x)], [B(i, x), -t(i, x)]]
        card([t(i, x) for x in range(N)], 2, 'eq')
        card([s(i, x) for x in range(N)], a - 2, 'le')
        card([c(i, x) for x in range(N)], b - 2, 'le')
    U = lambda x: P.id(('U', x)); E = lambda x, y: P.id(('E', x, y))
    for x in range(N):  # U_x -> OR_k t_kx ; t_kx -> U_x
        cl.append([-U(x)] + [t(k, x) for k in range(m)])
        for k in range(m): cl.append([-t(k, x), U(x)])
    for x, y in itertools.combinations(range(N), 2):
        ek = [P.id(('ek', k, x, y)) for k in range(m)]
        cl.append([-E(x, y)] + ek)
        for k in range(m):
            cl += [[-ek[k], t(k, x)], [-ek[k], t(k, y)], [-t(k, x), -t(k, y), E(x, y)]]
    for i in range(m):
        for j in range(m):
            if i == j: continue
            w = lambda x: P.id(('w', i, j, x))
            opts = []
            for x in range(N):
                cl += [[-w(x), A(i, x)], [-w(x), B(j, x)], [w(x), -A(i, x), -B(j, x)]]
                o = P.id(('fr', i, j, x)); cl += [[-o, w(x)], [-o, -U(x)]]; opts.append(o)
            for x, y in itertools.combinations(range(N), 2):
                o = P.id(('ne', i, j, x, y)); cl += [[-o, w(x)], [-o, w(y)], [-o, -E(x, y)]]; opts.append(o)
            g3 = P.id(('g3', i, j)); opts.append(g3)
            enc = CardEnc.atleast(lits=[w(x) for x in range(N)], bound=3, vpool=P, encoding=EncType.seqcounter)
            for cc in enc.clauses: cl.append([-g3] + cc)
            cl.append(opts)
    # light symmetry breaking: T_0 = {0,1}
    cl += [[t(0, 0)], [t(0, 1)]]
    return P, cl, (s, t, c)

def decode(model, a, b, N, m, s, t, c):
    M = set(l for l in model if l > 0); fam = []; fresh = N
    for i in range(m):
        S = [x for x in range(N) if s(i, x) in M]; T = [x for x in range(N) if t(i, x) in M]; C = [x for x in range(N) if c(i, x) in M]
        while len(S) < a - 2: S.append(fresh); fresh += 1
        while len(C) < b - 2: C.append(fresh); fresh += 1
        fam.append((sorted(S + T), sorted(T + C)))
    return fam

if __name__ == "__main__":
    a, b, N, m = map(int, sys.argv[1:5]); tl = float(sys.argv[5]) if len(sys.argv) > 5 else 600
    t0 = time.time(); P, cl, (s, t, c) = build(a, b, N, m)
    print(f"a={a} b={b} N={N} m={m} vars={P.top} clauses={len(cl)} build={time.time()-t0:.1f}s", flush=True)
    import threading
    with Solver(name='cadical195', bootstrap_with=cl) as S:
        timer = threading.Timer(tl, S.interrupt); timer.start()
        r = S.solve_limited(expect_interrupt=True); timer.cancel()
        res = {None: 'TIMEOUT', True: 'SAT', False: 'UNSAT'}[r]
        out = dict(a=a, b=b, N=N, m=m, result=res, secs=round(time.time() - t0, 1))
        if r:
            from check import check, f
            fam = decode(S.get_model(), a, b, N, m, s, t, c)
            out['check'] = check(fam, a, b); out['f'] = f(a, b)
            json.dump(dict(a=a, b=b, family=fam), open(f"data/memsat_a{a}_b{b}_N{N}_m{m}.json", "w"))
        print(json.dumps(out), flush=True)
