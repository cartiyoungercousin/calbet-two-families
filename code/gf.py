"""GF(2^16) arithmetic (poly x^16+x^12+x^3+x+1, primitive) and rank."""
import random
POLY = 0x1100B
EXP = [0] * (2 * 65535); LOG = [0] * 65536
x = 1
for i in range(65535):
    EXP[i] = x; LOG[x] = i
    x <<= 1
    if x & 0x10000: x ^= POLY
for i in range(65535, 2 * 65535): EXP[i] = EXP[i - 65535]
assert len(set(EXP[:65535])) == 65535
def mul(a, b):
    if a == 0 or b == 0: return 0
    return EXP[LOG[a] + LOG[b]]
def inv(a): return EXP[65535 - LOG[a]]
def rnd(): return random.randrange(1, 65536)
def rank(M):
    M = [row[:] for row in M]; r = 0; cols = len(M[0]) if M else 0
    for c in range(cols):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; iv = inv(M[r][c])
        M[r] = [mul(iv, v) for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [v ^ mul(f, w) for v, w in zip(M[i], M[r])]
        r += 1
    return r
def det(M):
    M = [row[:] for row in M]; n = len(M); d = 1
    for c in range(n):
        p = next((i for i in range(c, n) if M[i][c]), None)
        if p is None: return 0
        M[c], M[p] = M[p], M[c]; d = mul(d, M[c][c]); iv = inv(M[c][c])
        for i in range(c + 1, n):
            if M[i][c]:
                f = mul(M[i][c], iv); M[i] = [v ^ mul(f, w) for v, w in zip(M[i], M[c])]
    return d
