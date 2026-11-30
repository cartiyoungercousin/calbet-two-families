"""Folding test (candidate compression lemma).  For a valid general family, look for
pi: X -> [n] (n=a+b-2), injective on every A_i u B_i, such that the image family
(pi(A_i), pi(B_i)) is a VALID restricted family (condition 2 for all i!=j and all k).
If every valid family folds, the general conjecture follows from Theorem R."""
import sys, json, itertools
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
from check import check

def fold(fam, a, b, tl=None):
    n = a + b - 2
    X = sorted(set().union(*[set(A) | set(B) for A, B in fam]))
    P = IDPool(); cl = []
    p = lambda x, c: P.id(('p', x, c))
    for x in X:
        cl += CardEnc.equals([p(x, c) for c in range(n)], 1, vpool=P, encoding=EncType.pairwise).clauses
    Ts = [sorted(set(A) & set(B)) for A, B in fam]
    m = len(fam)
    for i, (A, B) in enumerate(fam):
        Y = sorted(set(A) | set(B))
        for c in range(n):
            for x, y in itertools.combinations(Y, 2):
                cl.append([-p(x, c), -p(y, c)])
    # image indicator vars (exact since injective on each Y_i)
    def img(tag, i, S):
        out = []
        for c in range(n):
            v = P.id((tag, i, c))
            cl.append([-v] + [p(x, c) for x in S])
            for x in S: cl.append([-p(x, c), v])
            out.append(v)
        return out
    Ai = [img('A', i, A) for i, (A, B) in enumerate(fam)]
    Bi = [img('B', i, B) for i, (A, B) in enumerate(fam)]
    Ti = [img('T', i, T) for i, T in enumerate(Ts)]
    for i in range(m):
        for j in range(m):
            if i == j: continue
            w = []
            for c in range(n):
                v = P.id(('w', i, j, c)); w.append(v)
                cl += [[-v, Ai[i][c]], [-v, Bi[j][c]]]
            for k in range(m):
                z = []
                for c in range(n):
                    v = P.id(('z', i, j, k, c)); z.append(v)
                    cl += [[-v, w[c]], [-v, -Ti[k][c]]]
                cl.append(z)
    cl.append([p(X[0], 0)])
    with Solver(name='cadical195', bootstrap_with=cl) as S:
        r = S.solve()
        if not r: return None
        mod = set(l for l in S.get_model() if l > 0)
        pi = {x: next(c for c in range(n) if p(x, c) in mod) for x in X}
    img_fam = [(sorted({pi[x] for x in A}), sorted({pi[x] for x in B})) for A, B in fam]
    assert check(img_fam, a, b)[0]
    return pi

if __name__ == "__main__":
    d = json.load(open(sys.argv[1])); a, b = d["a"], d["b"]
    fams = d["families"] if "families" in d else [dict(family=d["family"])]
    for t, ent in enumerate(fams):
        fam = ent["family"]
        if not check(fam, a, b)[0]:
            print(json.dumps(dict(idx=t, skipped="invalid"))); continue
        used = len(set().union(*[set(A) | set(B) for A, B in fam]))
        pi = fold(fam, a, b)
        print(json.dumps(dict(file=sys.argv[1].split("/")[-1], idx=t, m=len(fam), used=used, folds=pi is not None)), flush=True)
