r"""Simulated annealing for valid families of size m on [N] (counterexample / near-extremal search).
State: m items (S,T,C) as bitmasks.  Cost = number of ordered pairs (i,j), i != j, with
W = A_i & B_j inside some T_k (incl. W empty), plus duplicate penalty.  Move: in one pair,
swap the labels of two points (labels Z,S,T,C), which keeps all sizes.
Option --nonres: cost += big if the family is restricted (all U_i equal).
Usage: anneal.py a b N m iters seed [T0] [--nonres]"""
import sys, random, math, json, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from check import check, f

def pc(x): return bin(x).count('1')

def run(a, b, N, m, iters, seed, T0=0.6, nonres=False, init=None, log=None):
    rng = random.Random(seed); n = a + b - 2
    lab = []  # lab[i][x] in 'ZSTC'
    for i in range(m):
        if init: lab.append(list(init[i])); continue
        pts = list(range(N)); rng.shuffle(pts); L = ['Z'] * N
        for x in pts[:2]: L[x] = 'T'
        for x in pts[2:a]: L[x] = 'S'
        for x in pts[a:n]: L[x] = 'C'
        lab.append(L)
    def masks(L):
        S = T = C = 0
        for x, l in enumerate(L):
            if l == 'S': S |= 1 << x
            elif l == 'T': T |= 1 << x
            elif l == 'C': C |= 1 << x
        return S, T, C
    it = [masks(L) for L in lab]
    A = [s | t for s, t, c in it]; B = [c | t for s, t, c in it]; Tm = [t for s, t, c in it]
    cntW = {}; Tcnt = {}; Ucnt = [0] * N
    W = [[0] * m for _ in range(m)]
    def addW(w, d):
        if pc(w) <= 2: cntW[w] = cntW.get(w, 0) + d
    for i in range(m):
        Tcnt[Tm[i]] = Tcnt.get(Tm[i], 0) + 1
        for x in range(N):
            if Tm[i] >> x & 1: Ucnt[x] += 1
    for i in range(m):
        for j in range(m):
            if i != j: W[i][j] = A[i] & B[j]; addW(W[i][j], 1)
    def cost():
        c = cntW.get(0, 0)
        for w, k in cntW.items():
            if k and w:
                if pc(w) == 1:
                    if Ucnt[w.bit_length() - 1] > 0: c += k
                elif Tcnt.get(w, 0) > 0: c += k
        if nonres:
            us = set(a_ | b_ for a_, b_ in zip(A, B))
            if len(us) == 1: c += 5
        return c
    def setpair(i, S, T, C):
        oldT = Tm[i]
        for j in range(m):
            if j != i: addW(W[i][j], -1); addW(W[j][i], -1)
        Tcnt[oldT] -= 1
        for x in range(N):
            if oldT >> x & 1: Ucnt[x] -= 1
        A[i] = S | T; B[i] = C | T; Tm[i] = T
        Tcnt[T] = Tcnt.get(T, 0) + 1
        for x in range(N):
            if T >> x & 1: Ucnt[x] += 1
        for j in range(m):
            if j != i:
                W[i][j] = A[i] & B[j]; W[j][i] = A[j] & B[i]; addW(W[i][j], 1); addW(W[j][i], 1)
    cur = cost(); best = cur; bestlab = [L[:] for L in lab]
    for step in range(iters):
        temp = T0 * (1 - step / iters) + 0.02
        i = rng.randrange(m); L = lab[i]
        x, y = rng.sample(range(N), 2)
        if L[x] == L[y]: continue
        old = masks(L); L[x], L[y] = L[y], L[x]; new = masks(L)
        setpair(i, *new); c = cost()
        if c <= cur or rng.random() < math.exp((cur - c) / temp):
            cur = c
            if c < best:
                best = c; bestlab = [l[:] for l in lab]
                if best == 0: break
        else:
            L[x], L[y] = L[y], L[x]; setpair(i, *old)
        if log and step % 200000 == 0: print(json.dumps(dict(step=step, cur=cur, best=best)), file=log, flush=True)
    fam = []
    for L in bestlab:
        S, T, C = masks(L)
        fam.append(([x for x in range(N) if (S | T) >> x & 1], [x for x in range(N) if (C | T) >> x & 1]))
    return best, fam

if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith('--')]
    a, b, N, m, iters, seed = map(int, args[:6]); T0 = float(args[6]) if len(args) > 6 else 0.6
    best, fam = run(a, b, N, m, iters, seed, T0, '--nonres' in sys.argv)
    out = dict(a=a, b=b, N=N, m=m, seed=seed, best_cost=best, f=f(a, b))
    if best == 0:
        ok = check(fam, a, b)[0]; out['check'] = ok
        out['support'] = len(set().union(*[set(A) | set(B) for A, B in fam]))
        out['distinct_U'] = len(set(frozenset(A) | frozenset(B) for A, B in fam))
        json.dump(dict(a=a, b=b, family=fam), open(f"data/sa_a{a}_b{b}_N{N}_m{m}_s{seed}.json", "w"))
        if ok and m > f(a, b): out['COUNTEREXAMPLE'] = True
    print(json.dumps(out), flush=True)
