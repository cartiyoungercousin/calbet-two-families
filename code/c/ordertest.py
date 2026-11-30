"""For a total order on the classes calT, let p(i) = least diagonal-allowed label of row i
(P in calT with P disjoint from S_i u C_i; T_i always qualifies) and R* = (identity, p).
Test whether the count vector of R* has a unique realization (=> det M' != 0).
Usage: py ordertest.py orders file.json ..."""
import sys, json, random
from collections import Counter
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from monotest import moves
from uniqmono import solve

def test_order(fam, mv, cls, order):
    m = len(fam); rank = {t: r for r, t in enumerate(order)}
    diag = {}
    for (i, j, t) in mv:
        if i == j and (i not in diag or rank[t] < rank[diag[i]]): diag[i] = t
    sol = [(i, i, diag[i]) for i in range(m)]
    v = Counter(diag.values()); fix = [v[t] for t in range(len(cls))]
    st, other = solve(mv, m, len(cls), fix=fix, forbid=sol)
    return st, other, sol

if __name__ == "__main__":
    R = int(sys.argv[1]); rng = random.Random(3)
    for fn in sys.argv[2:]:
        d = json.load(open(fn)); fams = d["families"] if "families" in d else [dict(family=d["family"])]
        for k, ent in enumerate(fams):
            fam = ent["family"]; mv, T, cls = moves(fam)
            res = Counter(); ex = None
            for r in range(R):
                order = list(range(len(cls))); rng.shuffle(order)
                st, other, sol = test_order(fam, mv, cls, order)
                res[st] += 1
                if st == "OK" and ex is None: ex = [e for e in other if e not in sol]
            used = len(set().union(*[set(A) | set(B) for A, B in fam]))
            print(json.dumps(dict(file=fn.replace("\\", "/").split("/")[-1], idx=k, m=len(fam), used=used, ncls=len(cls), unique=res["INF"], nonunique=res["OK"], unk=res["UNK"], ex=ex)), flush=True)
