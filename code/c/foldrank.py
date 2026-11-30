"""Weak folding test for Lemma N (meet form).  A rainbow fold pi: X -> [n] (injective on every
Y_i = A_i u B_i) is a specialisation phi_0(x) = e_pi(x) of the generic phi.  Then
   M(phi_0, F)_ij = F_{pi(A_i) & pi(B_j)}  if |pi(A_i) & pi(B_j)| = 2, else 0,
with the C(n,2) coordinates F_e of F independent.  If this pair-variable matrix is nonsingular
over GF(2)(F) for ONE rainbow fold, then det M != 0 generically, i.e. Lemma N holds for the family.
(The image need NOT be a valid family: that stronger requirement is fold.py, which mostly fails.)
Usage: py foldrank.py samples file.json ..."""
import sys, os, json, random, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
from gf import rank, rnd
from collections import Counter

def folds(fam, n, samples, rng):
    X = sorted(set().union(*[set(A) | set(B) for A, B in fam]))
    P = IDPool(); cl = []
    p = lambda x, c: P.id(('p', x, c))
    for x in X: cl += CardEnc.equals([p(x, c) for c in range(n)], 1, vpool=P, encoding=EncType.pairwise).clauses
    for A, B in fam:
        Y = sorted(set(A) | set(B))
        for c in range(n):
            for x, y in itertools.combinations(Y, 2): cl.append([-p(x, c), -p(y, c)])
    with Solver(name='cadical195', bootstrap_with=cl) as S:
        got = 0; tries = 0
        while got < samples and tries < 5 * samples:
            tries += 1
            xs = rng.sample(X, min(2, len(X))); ass = [p(x, rng.randrange(n)) for x in xs] if got else []
            if not S.solve(assumptions=ass):
                if not ass: return
                continue
            mdl = set(l for l in S.get_model() if l > 0)
            pi = {x: next(c for c in range(n) if p(x, c) in mdl) for x in X}
            got += 1; yield pi

def test(fam, a, b, samples, rng):
    n = a + b - 2; m = len(fam); best = -1; nf = 0
    for pi in folds(fam, n, samples, rng):
        nf += 1
        val = {e: rnd() for e in itertools.combinations(range(n), 2)}
        Ah = [frozenset(pi[x] for x in A) for A, B in fam]; Bh = [frozenset(pi[x] for x in B) for A, B in fam]
        M = [[val[tuple(sorted(Ah[i] & Bh[j]))] if len(Ah[i] & Bh[j]) == 2 else 0 for j in range(m)] for i in range(m)]
        r = rank(M); best = max(best, r)
        if r == m: return dict(rainbow=True, full=True, folds_tried=nf)
    return dict(rainbow=nf > 0, full=False, folds_tried=nf, best=best)

if __name__ == "__main__":
    K = int(sys.argv[1]); rng = random.Random(5); tot = Counter()
    for fn in sys.argv[2:]:
        d = json.load(open(fn)); a, b = d["a"], d["b"]
        fams = d["families"] if "families" in d else [dict(family=d["family"])]
        for k, ent in enumerate(fams):
            fam = ent["family"]; used = len(set().union(*[set(A) | set(B) for A, B in fam]))
            if used <= a + b - 2: continue
            r = test(fam, a, b, K, rng); tot[(r.get("rainbow"), r.get("full"))] += 1
            print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=k, m=len(fam), used=used, **r)), flush=True)
    print("TOTAL (rainbow?, full?):", dict(tot), flush=True)
