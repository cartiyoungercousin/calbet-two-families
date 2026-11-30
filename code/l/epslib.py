"""Agent L: exact epsilon-expansion of det M(eps) over GF(2^16) by Newton interpolation.

det M(eps) is a polynomial of degree <= D in eps; evaluate at D+1 distinct nonzero field points and
interpolate.  Returns the coefficient list (lowest first)."""
import numpy as np
from numba import njit
from llib import gmul, ginv, gdet, EXP, LOG


@njit
def newton_coeffs(xs, ys):
    n = xs.shape[0]
    c = ys.copy()
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            num = c[i] ^ c[i - 1]
            den = xs[i] ^ xs[i - j]
            c[i] = gmul(num, ginv(den))
    # convert Newton form to monomial coefficients
    coef = np.zeros(n, dtype=np.int64)
    # Horner on Newton basis: p = c0 + (x-x0)(c1 + (x-x1)(c2 + ...))
    for k in range(n - 1, -1, -1):
        # coef <- coef*(x - x_k) + c_k
        new = np.zeros(n, dtype=np.int64)
        for t in range(n - 1):
            if coef[t] != 0:
                new[t + 1] ^= coef[t]
                new[t] ^= gmul(coef[t], xs[k])
        new[0] ^= c[k]
        coef = new
    return coef


def eps_expand(matfun, D, rng):
    """matfun(eps) -> matrix (numpy int64).  Returns coefficients of det, lowest first."""
    xs = []
    seen = set()
    while len(xs) < D + 1:
        v = rng.randrange(1, 65536)
        if v not in seen:
            seen.add(v); xs.append(v)
    xs = np.array(xs, dtype=np.int64)
    ys = np.array([gdet(matfun(int(x))) for x in xs], dtype=np.int64)
    return newton_coeffs(xs, ys)


def lowest(coef):
    for k, c in enumerate(coef):
        if c != 0:
            return k, int(c)
    return None, 0
