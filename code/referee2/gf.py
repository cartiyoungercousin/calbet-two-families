"""GF(2^16) arithmetic and linear algebra (numpy-vectorised), written for referee round 2.

Elements are ints in [0, 65536). Addition is XOR. Multiplication via log/antilog tables
for the primitive polynomial x^16 + x^12 + x^3 + x + 1.
"""
import numpy as np
import random

POLY = 0x1100B
Q = 1 << 16
ORD = Q - 1

EXP = np.zeros(2 * ORD + 2, dtype=np.int64)
LOG = np.zeros(Q, dtype=np.int64)
_x = 1
for _i in range(ORD):
    EXP[_i] = _x
    LOG[_x] = _i
    _x <<= 1
    if _x & Q:
        _x ^= POLY
assert _x == 1, "polynomial not primitive"
for _i in range(ORD, 2 * ORD + 2):
    EXP[_i] = EXP[_i - ORD]
# sanity: generator has full order
assert len(set(EXP[:ORD].tolist())) == ORD
EXPL = EXP.tolist()
LOGL = LOG.tolist()


def mul(a, b):
    if a == 0 or b == 0:
        return 0
    return EXPL[LOGL[a] + LOGL[b]]


def inv(a):
    assert a != 0
    return EXPL[(ORD - LOGL[a]) % ORD]


def vmul(x, s):
    """numpy array x times scalar s."""
    x = np.asarray(x, dtype=np.int64)
    if s == 0:
        return np.zeros_like(x)
    out = EXP[LOG[x] + LOGL[s]]
    out[x == 0] = 0
    return out


def emul(x, y):
    """elementwise product of numpy arrays."""
    x = np.asarray(x, dtype=np.int64)
    y = np.asarray(y, dtype=np.int64)
    out = EXP[LOG[x] + LOG[y]]
    out[(x == 0) | (y == 0)] = 0
    return out


def matmul(A, B):
    A = np.asarray(A, dtype=np.int64)
    B = np.asarray(B, dtype=np.int64)
    m, k = A.shape
    k2, n = B.shape
    assert k == k2
    out = np.zeros((m, n), dtype=np.int64)
    for t in range(k):
        col = A[:, t]
        row = B[t, :]
        if not col.any() or not row.any():
            continue
        prod = EXP[LOG[col][:, None] + LOG[row][None, :]]
        prod[(col == 0)[:, None] | (row == 0)[None, :]] = 0
        out ^= prod
    return out


def rnd(rng=random):
    return rng.randrange(1, Q)


def rndvec(k, rng=random):
    return np.array([rng.randrange(Q) for _ in range(k)], dtype=np.int64)


def rndmat(r, c, rng=random):
    return np.array([[rng.randrange(Q) for _ in range(c)] for _ in range(r)], dtype=np.int64).reshape(r, c)


def rref(M):
    """returns (R, pivots) reduced row echelon form."""
    R = np.array(M, dtype=np.int64, copy=True)
    if R.size == 0:
        return R, []
    rows, cols = R.shape
    piv = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        nz = np.nonzero(R[r:, c])[0]
        if len(nz) == 0:
            continue
        p = r + nz[0]
        if p != r:
            R[[r, p]] = R[[p, r]]
        R[r] = vmul(R[r], inv(int(R[r, c])))
        col = R[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr):
            # R[nzr] ^= col[nzr] * R[r]
            f = col[nzr]
            rowv = R[r]
            prod = EXP[LOG[f][:, None] + LOG[rowv][None, :]]
            prod[(rowv == 0)[None, :].repeat(len(nzr), 0)] = 0
            R[nzr] ^= prod
        piv.append(c)
        r += 1
    return R, piv


def rank(M):
    M = np.asarray(M, dtype=np.int64)
    if M.size == 0:
        return 0
    return len(rref(M)[1])


def det(M):
    R = np.array(M, dtype=np.int64, copy=True)
    n = R.shape[0]
    assert R.shape == (n, n)
    d = 1
    for c in range(n):
        nz = np.nonzero(R[c:, c])[0]
        if len(nz) == 0:
            return 0
        p = c + nz[0]
        if p != c:
            R[[c, p]] = R[[p, c]]
        pv = int(R[c, c])
        d = mul(d, pv)
        ip = inv(pv)
        below = R[c + 1:, c]
        nzr = np.nonzero(below)[0]
        if len(nzr):
            f = vmul(below[nzr], ip)
            rowv = R[c]
            prod = EXP[LOG[f][:, None] + LOG[rowv][None, :]]
            prod[(rowv == 0)[None, :].repeat(len(nzr), 0)] = 0
            R[c + 1 + nzr] ^= prod
    return d


def nullspace(M):
    """basis (rows) of {x : M x = 0}."""
    M = np.asarray(M, dtype=np.int64)
    rows, cols = M.shape
    R, piv = rref(M)
    free = [c for c in range(cols) if c not in piv]
    basis = []
    for fc in free:
        x = np.zeros(cols, dtype=np.int64)
        x[fc] = 1
        for r, pc in enumerate(piv):
            x[pc] = R[r, fc]  # char 2: -R = R
        basis.append(x)
    return np.array(basis, dtype=np.int64).reshape(len(basis), cols)


def selftest():
    rng = random.Random(1)
    for _ in range(200):
        a, b, c = rnd(rng), rnd(rng), rnd(rng)
        assert mul(a, mul(b, c)) == mul(mul(a, b), c)
        assert mul(a, b ^ c) == mul(a, b) ^ mul(a, c)
        assert mul(a, inv(a)) == 1
    # det multiplicative, rank of product
    for _ in range(20):
        n = rng.randrange(1, 7)
        A, B = rndmat(n, n, rng), rndmat(n, n, rng)
        assert det(matmul(A, B)) == mul(det(A), det(B))
        k = rng.randrange(0, n + 1)
        L, Rm = rndmat(n, k, rng), rndmat(k, n, rng)
        assert rank(matmul(L, Rm)) == k
        N = nullspace(matmul(L, Rm))
        assert N.shape[0] == n - k
        if N.shape[0]:
            assert not matmul(matmul(L, Rm), N.T).any()
    return True


if __name__ == "__main__":
    print("gf selftest", selftest())
