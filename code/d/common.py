"""Agent D: shared helpers.  Families as bitmask pairs (A,B); N_K evaluated over GF(2^16)
with phi|_K = identity, psi generic outside K, Lambda_K = sum_{c in T_K} lam_c e_r^* ^ e_s^*.
Reuses the referee's independent GF(2^16) arithmetic (rgf) and loader (t3_theorems.load_stored)."""
import os, sys, random
from itertools import combinations
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "referee"))
import rgf, rfam
from rfam import pc, elems, bits, Fam
mul = rgf.mul


def load_all():
    import t3_theorems
    return t3_theorems.load_stored()


def detsub(psi, rows, cols):
    """det of psi[rows, cols] (rows: coordinate labels in K, cols: outside points)."""
    if not rows:
        return 1
    return rgf.det([[psi[y][r] for y in cols] for r in rows])


class NK:
    def __init__(self, items, K, rng, Tsel=None):
        """Tsel: optional set of T-pairs (bitmasks) to use as support of Lambda (default: T_K)."""
        self.items = items
        self.K = K
        self.Kl = elems(K)
        X = 0
        for A, B in items:
            X |= A | B
        self.O = elems(X & ~K)
        self.psi = {y: {r: rgf.rnd(rng) for r in self.Kl} for y in self.O}
        Ts = {A & B for A, B in items}
        self.TK = sorted(t for t in Ts if t & ~K == 0) if Tsel is None else sorted(Tsel)
        self.lam = {t: rgf.rnd(rng) for t in self.TK}
        self.dc = {}
        self.adj = {}
        for t in self.TK:
            r, s = elems(t)
            self.adj.setdefault(r, []).append((s, self.lam[t]))
            self.adj.setdefault(s, []).append((r, self.lam[t]))

    def vec(self, p):
        if (self.K >> p) & 1:
            return {p: 1}
        return self.psi[p]

    def Lam(self, u, v):
        x, y = self.vec(u), self.vec(v)
        s = 0
        for t in self.TK:
            r, q = elems(t)
            a = mul(x.get(r, 0), y.get(q, 0)) ^ mul(x.get(q, 0), y.get(r, 0))
            if a:
                s ^= mul(self.lam[t], a)
        return s

    def detZ(self, Z):
        d = self.dc.get(Z)
        if d is None:
            rows = elems(self.K & ~Z)
            cols = elems(Z & ~self.K)
            d = detsub(self.psi, rows, cols)
            self.dc[Z] = d
        return d

    def entry(self, i, j):
        A = self.items[i][0]
        B = self.items[j][1]
        W = A & B
        if pc(W) > 2:
            return 0
        s = 0
        for Q in combinations(elems(A), 2):
            qm = bits(Q)
            if W & ~qm:
                continue
            l = self.Lam(*Q)
            if not l:
                continue
            d = self.detZ((A & ~qm) | B)
            if d:
                s ^= mul(l, d)
        return s

    def matrix(self, idx=None):
        idx = list(range(len(self.items))) if idx is None else idx
        return [[self.entry(i, j) for j in idx] for i in idx]


def detNK(items, K, seed, tries=3, idx=None, Tsel=None):
    rng = random.Random(seed)
    for _ in range(tries):
        if rgf.det(NK(items, K, rng, Tsel).matrix(idx)):
            return True
    return False


def scc_blocks(items):
    """strong components of the generic M-support (i->j iff |A_i & B_j| <= 2)."""
    m = len(items)
    adj = [[j for j in range(m) if j != i and pc(items[i][0] & items[j][1]) <= 2] for i in range(m)]
    index = {}; low = {}; st = []; on = set(); out = []; cnt = [0]
    sys.setrecursionlimit(100000)
    def sc(v):
        index[v] = low[v] = cnt[0]; cnt[0] += 1; st.append(v); on.add(v)
        for w in adj[v]:
            if w not in index:
                sc(w); low[v] = min(low[v], low[w])
            elif w in on:
                low[v] = min(low[v], index[w])
        if low[v] == index[v]:
            comp = []
            while True:
                w = st.pop(); on.discard(w); comp.append(w)
                if w == v:
                    break
            out.append(sorted(comp))
    for v in range(m):
        if v not in index:
            sc(v)
    return out
