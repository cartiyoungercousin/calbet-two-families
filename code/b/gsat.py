r"""General-ground-set SAT model for Calbet's two-families conjecture.

Pairs i = 0..m-1 on points 0..N-1 (N >= n = a+b-2).  Each (i,x) gets exactly one
label in {Z, C, S, T}:  S_i = A_i \ T_i, C_i = B_i \ T_i, T_i = A_i & B_i, Z = unused.
Exact sizes |S_i| = a-2, |T_i| = 2, |C_i| = b-2.  (WLOG: condition 2 is monotone in
the S_i, C_i, so any family on [N] can be padded to exact sizes inside [N].)
Condition: for i != j, W = A_i & B_j is not inside any T_k, i.e.
   W has a point outside U = union T_k, or a 2-subset that is not a T_k, or |W| >= 3.
Redundant (k = i, k = j): S_i & B_j != {} and A_i & C_j != {}.
Symmetry breaking (valid lex-leader for the residual group):
   pair 0 fixed: T={0,1}, S={2..a-1}, C={a..n-1}, Z={n..N-1};
   rows 1..m-1 lex-decreasing (strict: pairs are distinct), entries ordered T>S>C>Z;
   columns lex-decreasing (top to bottom) inside each block of row 0.
Usage: gsat.py a b N m [timeout_s] [--norestrict] [--out file]
  --norestrict : additionally require some pair to use a point >= n (a non-restricted family)."""
import sys, time, json, itertools, threading, os
from pysat.formula import IDPool, CNF
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

def build(a, b, N, m, norestrict=False, symbreak=True, extra=None, rowgroups=None):
    n = a + b - 2
    P = IDPool(); cl = []
    L = {}
    for i in range(m):
        for x in range(N):
            for k in 'ZCST':
                L[k, i, x] = P.id((k, i, x))
    s = lambda i, x: L['S', i, x]; t = lambda i, x: L['T', i, x]
    c = lambda i, x: L['C', i, x]; z = lambda i, x: L['Z', i, x]
    def card(lits, bound, kind):
        f = {'le': CardEnc.atmost, 'eq': CardEnc.equals, 'ge': CardEnc.atleast}[kind]
        cl.extend(f(lits=lits, bound=bound, vpool=P, encoding=EncType.seqcounter).clauses)
    A = {}; B = {}
    for i in range(m):
        for x in range(N):
            lab = [z(i, x), c(i, x), s(i, x), t(i, x)]
            cl.append(lab)
            for u, v in itertools.combinations(lab, 2): cl.append([-u, -v])
            A[i, x] = P.id(('A', i, x)); B[i, x] = P.id(('B', i, x))
            cl += [[-A[i, x], s(i, x), t(i, x)], [A[i, x], -s(i, x)], [A[i, x], -t(i, x)]]
            cl += [[-B[i, x], c(i, x), t(i, x)], [B[i, x], -c(i, x)], [B[i, x], -t(i, x)]]
        card([t(i, x) for x in range(N)], 2, 'eq')
        card([s(i, x) for x in range(N)], a - 2, 'eq')
        card([c(i, x) for x in range(N)], b - 2, 'eq')
    U = {x: P.id(('U', x)) for x in range(N)}
    for x in range(N):
        cl.append([-U[x]] + [t(k, x) for k in range(m)])
        for k in range(m): cl.append([-t(k, x), U[x]])
    E = {}
    for x, y in itertools.combinations(range(N), 2):
        E[x, y] = P.id(('E', x, y)); ek = []
        for k in range(m):
            e = P.id(('ek', k, x, y)); ek.append(e)
            cl += [[-e, t(k, x)], [-e, t(k, y)], [-t(k, x), -t(k, y), e]]
        cl.append([-E[x, y]] + ek)
        for e in ek: cl.append([-e, E[x, y]])
    for i in range(m):
        for j in range(m):
            if i == j: continue
            w = {}
            for x in range(N):
                w[x] = P.id(('w', i, j, x))
                cl += [[-w[x], A[i, x]], [-w[x], B[j, x]], [w[x], -A[i, x], -B[j, x]]]
            opts = []
            for x in range(N):
                o = P.id(('fr', i, j, x)); cl += [[-o, w[x]], [-o, -U[x]]]; opts.append(o)
            for x, y in itertools.combinations(range(N), 2):
                o = P.id(('ne', i, j, x, y)); cl += [[-o, w[x]], [-o, w[y]], [-o, -E[x, y]]]; opts.append(o)
            g3 = P.id(('g3', i, j)); opts.append(g3)
            enc = CardEnc.atleast(lits=[w[x] for x in range(N)], bound=3, vpool=P, encoding=EncType.seqcounter)
            for cc in enc.clauses: cl.append([-g3] + cc)
            cl.append(opts)
            # redundant Bollobas clauses
            r1 = []; r2 = []
            for x in range(N):
                o = P.id(('b1', i, j, x)); cl += [[-o, s(i, x)], [-o, B[j, x]]]; r1.append(o)
                o = P.id(('b2', i, j, x)); cl += [[-o, A[i, x]], [-o, c(j, x)]]; r2.append(o)
            cl.append(r1); cl.append(r2)
    if symbreak:
        lab0 = ['T'] * 2 + ['S'] * (a - 2) + ['C'] * (b - 2) + ['Z'] * (N - n)
        for x in range(N): cl.append([L[lab0[x], 0, x]])
        # order encoding of entries: ge1 = C|S|T, ge2 = S|T, ge3 = T
        for i in range(m):
            for x in range(N):
                g1 = P.id(('ge', 1, i, x)); g2 = P.id(('ge', 2, i, x))
                cl += [[-g1, c(i, x), s(i, x), t(i, x)], [g1, -c(i, x)], [g1, -s(i, x)], [g1, -t(i, x)]]
                cl += [[-g2, s(i, x), t(i, x)], [g2, -s(i, x)], [g2, -t(i, x)]]
        def G(i, x, l):
            return P.id(('ge', l, i, x)) if l < 3 else t(i, x)
        def lex_ge(seqA, seqB, strict):
            """seqA >= seqB lexicographically (strict if strict); seq = list of (i,x)."""
            eq_prev = None
            for pos, ((ia, xa), (ib, xb)) in enumerate(zip(seqA, seqB)):
                # at this position, if prefix equal: entryA >= entryB, i.e. for each level, ge(B) -> ge(A)
                for l in (1, 2, 3):
                    base = [-G(ib, xb, l), G(ia, xa, l)]
                    cl.append(base if eq_prev is None else [-eq_prev] + base)
                # eq_next -> prefix equal incl this pos;  (eq_prev & entries equal) -> eq_next
                eq = P.id(('eq', ia, xa, ib, xb, pos))
                eqs = []
                for l in (1, 2, 3):
                    ga, gb = G(ia, xa, l), G(ib, xb, l)
                    # if not eq then (prefix not equal or entries differ). we need: eq_prev & same -> eq
                    eqs.append((ga, gb))
                # eq <-> eq_prev & all levels equal.  Only need: eq_prev & all equal -> eq  (eq used positively above as guard)
                # Given lex_ge clauses force geB->geA, entries differ iff some level geA & ~geB.
                diff = []
                for l, (ga, gb) in enumerate(eqs):
                    d = P.id(('df', ia, xa, ib, xb, pos, l)); diff.append(d)
                    cl.append([-ga, gb, d])
                # eq_prev & no diff -> eq   (d means a difference may exist; d is free otherwise which only weakens)
                cl.append(([] if eq_prev is None else [-eq_prev]) + diff + [eq])
                # make d sound: d -> ga & ~gb
                for l, (ga, gb) in enumerate(eqs):
                    cl.extend([[-diff[l], ga], [-diff[l], -gb]])
                eq_prev = eq
            if strict and eq_prev is not None:
                cl.append([-eq_prev])
        for grp in (rowgroups or [list(range(1, m))]):
            for i, i2 in zip(grp, grp[1:]):
                lex_ge([(i, x) for x in range(N)], [(i2, x) for x in range(N)], True)
        blocks = [range(0, 2), range(2, a), range(a, n), range(n, N)]
        for blk in blocks:
            blk = list(blk)
            for x, y in zip(blk, blk[1:]):
                lex_ge([(i, x) for i in range(1, m)], [(i, y) for i in range(1, m)], False)
    if norestrict:
        cl.append([z(i, x) for i in range(m) for x in range(n)])  # some pair has a Z inside [n]
    if extra: cl.extend(extra(P, L))
    return P, cl, L

def decode(model, a, b, N, m, L):
    M = set(l for l in model if l > 0); fam = []
    for i in range(m):
        S = [x for x in range(N) if L['S', i, x] in M]; T = [x for x in range(N) if L['T', i, x] in M]
        C = [x for x in range(N) if L['C', i, x] in M]
        fam.append((sorted(S + T), sorted(T + C)))
    return fam

def run(a, b, N, m, tl=600, norestrict=False, out=None, symbreak=True, solver='cadical195'):
    t0 = time.time(); P, cl, L = build(a, b, N, m, norestrict, symbreak)
    info = dict(a=a, b=b, N=N, m=m, norestrict=norestrict, vars=P.top, clauses=len(cl), build=round(time.time() - t0, 1))
    with Solver(name=solver, bootstrap_with=cl) as S:
        timer = threading.Timer(tl, S.interrupt); timer.start()
        r = S.solve_limited(expect_interrupt=True); timer.cancel()
        info['result'] = {None: 'TIMEOUT', True: 'SAT', False: 'UNSAT'}[r]
        info['secs'] = round(time.time() - t0, 1)
        if r:
            sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
            from check import check, f
            fam = decode(S.get_model(), a, b, N, m, L)
            info['check'] = check(fam, a, b)[0]; info['f'] = f(a, b)
            info['support'] = len(set().union(*[set(A) | set(B) for A, B in fam]))
            if out: json.dump(dict(a=a, b=b, family=fam), open(out, 'w'))
    return info

if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith('--')]
    if '--out' in sys.argv: args.remove(sys.argv[sys.argv.index('--out') + 1])
    if '--solver' in sys.argv: args.remove(sys.argv[sys.argv.index('--solver') + 1])
    a, b, N, m = map(int, args[:4]); tl = float(args[4]) if len(args) > 4 else 600
    out = None
    if '--out' in sys.argv: out = sys.argv[sys.argv.index('--out') + 1]; args = args
    solver = sys.argv[sys.argv.index('--solver') + 1] if '--solver' in sys.argv else 'cadical195'
    args = [x for x in args if x != solver]
    print(json.dumps(run(a, b, N, m, tl, '--norestrict' in sys.argv, out, '--nosym' not in sys.argv, solver)), flush=True)
