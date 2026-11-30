"""Referee: GF(2^16) arithmetic and linear algebra (independent of the agents' gf.py)."""
import random

POLY = 0x1002D  # x^16 + x^5 + x^3 + x^2 + 1
Q = 1 << 16
EXP = [0] * (2 * Q)
LOG = [0] * Q
_x = 1
for _e in range(Q - 1):
    EXP[_e] = _x
    LOG[_x] = _e
    _x <<= 1
    if _x & Q:
        _x ^= POLY
assert _x == 1 and len(set(EXP[:Q - 1])) == Q - 1, "POLY not primitive"
for _e in range(Q - 1, 2 * Q):
    EXP[_e] = EXP[_e - (Q - 1)]


def mul(a, b):
    if a == 0 or b == 0:
        return 0
    return EXP[LOG[a] + LOG[b]]


def inv(a):
    return EXP[(Q - 1) - LOG[a]]


def rnd(rng):
    return rng.randrange(1, Q)


def rank(rows):
    """rank of a matrix given as list of lists over GF(2^16); destroys a copy only."""
    M = [list(r) for r in rows]
    if not M:
        return 0
    ncol = len(M[0])
    r = 0
    for c in range(ncol):
        piv = None
        for i in range(r, len(M)):
            if M[i][c]:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        iv = inv(M[r][c])
        pr = [mul(iv, v) for v in M[r]]
        M[r] = pr
        lp = [LOG[v] if v else -1 for v in pr]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = LOG[M[i][c]]
                row = M[i]
                for cc in range(c, ncol):
                    if lp[cc] >= 0:
                        row[cc] ^= EXP[f + lp[cc]]
        r += 1
        if r == len(M):
            break
    return r


def det(rows):
    M = [list(r) for r in rows]
    n = len(M)
    d = 1
    for c in range(n):
        piv = None
        for i in range(c, n):
            if M[i][c]:
                piv = i
                break
        if piv is None:
            return 0
        M[c], M[piv] = M[piv], M[c]
        d = mul(d, M[c][c])
        iv = inv(M[c][c])
        for i in range(c + 1, n):
            if M[i][c]:
                f = mul(M[i][c], iv)
                lf = LOG[f]
                ri, rc = M[i], M[c]
                for cc in range(c, n):
                    if rc[cc]:
                        ri[cc] ^= EXP[lf + LOG[rc[cc]]]
    return d


def matinv(rows):
    n = len(rows)
    M = [list(r) + [1 if i == j else 0 for j in range(n)] for i, r in enumerate(rows)]
    for c in range(n):
        piv = next(i for i in range(c, n) if M[i][c])
        M[c], M[piv] = M[piv], M[c]
        iv = inv(M[c][c])
        M[c] = [mul(iv, v) for v in M[c]]
        for i in range(n):
            if i != c and M[i][c]:
                f = M[i][c]
                M[i] = [v ^ mul(f, w) for v, w in zip(M[i], M[c])]
    return [r[n:] for r in M]


def rank_gf2(rows_bits):
    """rank over GF(2) of rows given as python ints."""
    basis = {}
    r = 0
    for v in rows_bits:
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                r += 1
                break
    return r
