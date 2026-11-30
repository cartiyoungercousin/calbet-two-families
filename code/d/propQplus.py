"""Proposition Q+ test (|X| = n+1, U = X, K = X - x, F supported on a graph G containing T_K plus
fake pairs {v,s}).  Condition: for every T-neighbour v of x there is s in K, s != v, s not a cross
point of I_x, such that {v,s} is a T_K-pair or is not a 2-element cross intersection A_i & B_j
(i != j) inside K.  Also numerically confirms det N != 0 with the corresponding F on certified x."""
import json, sys, random
from itertools import combinations
from common import *


def crossdata(items, X):
    W2 = set()
    for i, (A, _) in enumerate(items):
        for j, (_, B) in enumerate(items):
            if i != j and pc(A & B) == 2: W2.add(A & B)
    return W2


def certs(items, X):
    Ts = {A & B for A, B in items}; W2 = crossdata(items, X)
    out = []
    for x in elems(X):
        K = X & ~(1 << x)
        I = [i for i, (A, B) in enumerate(items) if (A & B) >> x & 1]
        Z = set()
        for i in I:
            for j in I:
                W = items[i][0] & items[j][1]
                if i != j and pc(W) == 2: Z.add(elems(W & ~(1 << x))[0])
        Nx = {elems(T & ~(1 << x))[0] for T in Ts if T >> x & 1}
        choice = {}
        for v in Nx:
            cand = [s for s in elems(K) if s != v and s not in Z and
                    (((1 << v) | (1 << s)) in Ts or ((1 << v) | (1 << s)) not in W2)]
            if not cand: break
            # prefer a genuine T-pair
            gen = [s for s in cand if ((1 << v) | (1 << s)) in Ts]
            choice[v] = gen[0] if gen else cand[0]
        else:
            out.append((x, choice))
    return out


def numeric(items, X, x, choice, n, seed):
    """meet matrix with phi|_K = id, phi(x) generic, F = Lambda_K + fake pairs {v, choice[v]}."""
    K = X & ~(1 << x)
    Ts = {A & B for A, B in items}
    G = {t for t in Ts if t & ~K == 0} | {(1 << v) | (1 << s) for v, s in choice.items()}
    nk = NK(items, K, random.Random(seed), Tsel=G)
    return rgf.det(nk.matrix()) != 0


if __name__ == "__main__":
    from collections import Counter
    for f in sys.argv[1:]:
        c = Counter()
        for l in open(f):
            r = json.loads(l); n = r["a"] + r["b"] - 2
            items = [(bits(A), bits(B)) for A, B in r["family"]]
            X = Fam(items).X()
            cs = certs(items, X)
            if not cs: c["no x"] += 1; continue
            x, ch = cs[0]
            c["Q+ holds, det!=0" if any(numeric(items, X, x, ch, n, s) for s in range(3)) else "Q+ holds, DET ZERO"] += 1
        print(f, dict(c))
