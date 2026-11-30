"""Agent F: end-to-end check of Criterion P certificates with the referee meet matrix (via agent D's
tri.end_to_end): G = random GF(2^16) alternating matrix supported on H = 𝒯 + used edges, phibar = its
symplectic factor, order from the CP-SAT solution; require M_ij = 0 for j before i and det M != 0."""
import sys, json, random
from fcommon import *
sys.path.insert(0, os.path.join(HERE, "..", "d"))
import tri, rgf, rmat
from critP import solve


def e2e(items, a, b, rng):
    st, cert = solve(items, a, b)
    assert st == "OK"
    X = X_of(items); pts = elems(X); idx = {x: k for k, x in enumerate(pts)}; N = len(pts)
    H = {A & B for A, B in items} | {bits(e) for e in cert["used"]}
    G = [[0] * N for _ in range(N)]
    for e in H:
        p, q = elems(e); c = rgf.rnd(rng) or 1
        G[idx[p]][idx[q]] = G[idx[q]][idx[p]] = c
    Psi, s = rmat.symplectic_psi(G, N); d = 2 * s
    phib = {x: [Psi[r][idx[x]] for r in range(d)] for x in pts}
    trio, nz, diag = tri.end_to_end(items, a, b, cert["order"], phib, d, rng)
    return trio, nz, d


if __name__ == "__main__":
    rng = random.Random(7); jobs = []
    for path in sys.argv[2:]:
        for l in open(path):
            r = json.loads(l)
            for c in r["cores"]:
                n = c["a"] + c["b"] - 2
                if c["nonU"] == 0 and c["excess"] == 1 and (n + 1) % 2 == 1:
                    jobs.append((r["name"], c["a"], c["b"], [(bits(A), bits(B)) for A, B in c["items"]]))
    rng.shuffle(jobs); jobs = jobs[:int(sys.argv[1])]
    ok = 0; bad = []
    for name, a, b, items in jobs:
        for t in range(3):     # Schwartz-Zippel retries on a zero
            trio, nz, d = e2e(items, a, b, rng)
            if trio and nz: break
        ok += trio and nz
        if not (trio and nz): bad.append(name)
        assert d == a + b - 2
    print(dict(checked=len(jobs), passed=ok, failed=bad))
