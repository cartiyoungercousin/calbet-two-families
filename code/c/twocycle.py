"""Test the '2-cycle lemma': for every n-set K and every pair i != j with both top-part cross
entries N_ij, N_ji nonzero, the 2x2 minor N_ii N_jj + N_ij N_ji of the T_K-top-part matrix is
nonzero (GF(2^16), 3 random points; zero at all 3 => reported).  Usage: py twocycle.py maxK file..."""
import sys, json, itertools, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lemmaN1b import meet_special
from gf import mul
from collections import Counter
maxK = int(sys.argv[1]); tot = Counter()
for fn in sys.argv[2:]:
    d = json.load(open(fn)); a, b = d["a"], d["b"]; n = a + b - 2
    for k, ent in enumerate(d["families"] if "families" in d else [dict(family=d["family"])]):
        P = [(frozenset(A), frozenset(B)) for A, B in ent["family"]]; m = len(P)
        X = sorted(set().union(*[A | B for A, B in P]))
        if len(X) <= n or m > 16: continue
        for K in list(itertools.combinations(X, n))[:maxK]:
            Ms = [meet_special(P, n, set(K), s) for s in range(3)]
            for i, j in itertools.combinations(range(m), 2):
                if not any(M[i][j] and M[j][i] for M in Ms): continue
                vals = [mul(M[i][i], M[j][j]) ^ mul(M[i][j], M[j][i]) for M in Ms]
                diag0 = all(mul(M[i][i], M[j][j]) == 0 for M in Ms)
                key = ("diag0" if diag0 else "diag!=0", "minor0" if not any(vals) else "minor!=0")
                tot[key] += 1
                if key == ("diag!=0", "minor0"):
                    print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=k, K_out=sorted(set(X) - set(K)), pair=[i, j])), flush=True)
print("TOTAL", dict(tot), flush=True)
