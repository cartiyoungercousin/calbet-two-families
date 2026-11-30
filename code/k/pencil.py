"""Singular-pencil structure of D' failures (round 5).
For a failing orientation x of P: S(a') = sum_w a'_w N_w (Schur complement of M_0(x) on Pi), with one
fixed generic beta.  N_w = S(e_w).  Report:
  r      = generic rank of S (random a'),  n = |Pi|
  dim of the common right kernel  ∩_w ker N_w,   common left kernel  ∩_w ker N_w^T
  U_R    = span of right kernel vectors of S(a') over random a' (dim);  U_L likewise
  compression search: V0 = U_R, W0 = sum_w N_w V0; iterate V <- {v : N_w v in W for all w}, W <- sum N_w V
  until stable; report (dim V, dim W) — a compression space iff dim V > dim W (dually from U_L).
usage: pencil.py file.jsonl [maxfam]"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd, rank, nullspace, mul
import itools
from itools import M0, pair
from schurdiag import schur

rng = random.Random(12)


def matvec(M, v):
    out = []
    for row in M:
        s = 0
        for a_, b_ in zip(row, v):
            if a_ and b_: s ^= mul(a_, b_)
        out.append(s)
    return out


def span_basis(vecs, n):
    """row-reduced basis of span(vecs)"""
    if not vecs: return []
    r = rank(vecs)
    # simple: greedy add
    basis = []
    for v in vecs:
        if rank(basis + [v]) > len(basis): basis.append(v)
        if len(basis) == r: break
    return basis


def transpose(M): return [list(c) for c in zip(*M)]


def preimage(Ns, Wb, n):
    """{v : N v in span(Wb) for all N}: v such that (proj onto complement of W)(N v) = 0.
    Build constraint rows: for a basis C of W^perp (left), rows c^T N."""
    # W^perp = nullspace of Wb (as rows) : vectors c with c . w = 0
    Cperp = nullspace(Wb, n) if Wb else [[int(i == j) for j in range(n)] for i in range(n)]
    rows = []
    for N in Ns:
        NT = transpose(N)
        for c in Cperp:
            rows.append(matvec(NT, c))   # (c^T N)^T = N^T c
    if not rows: return [[int(i == j) for j in range(n)] for i in range(n)]
    return nullspace(rows, n)


def analyse(Ns, n):
    rg = []
    ker_vecs, lker_vecs = [], []
    for _ in range(n + 4):
        a = [rnd(rng) for _ in Ns]
        S = [[0] * n for _ in range(n)]
        for c, N in zip(a, Ns):
            for i in range(n):
                for j in range(n):
                    if N[i][j]: S[i][j] ^= mul(c, N[i][j])
        rg.append(rank(S))
        ker_vecs += nullspace(S, n); lker_vecs += nullspace(transpose(S), n)
    r = max(rg)
    stackR = [row for N in Ns for row in N]                     # common right kernel: N v = 0 for all
    ckR = nullspace(stackR, n)
    stackL = [row for N in Ns for row in transpose(N)]
    ckL = nullspace(stackL, n)
    UR = span_basis(ker_vecs, n); UL = span_basis(lker_vecs, n)
    V = UR
    for _ in range(n + 2):
        W = span_basis([matvec(N, v) for N in Ns for v in V], n)
        V2 = preimage(Ns, W, n)
        if len(V2) == len(V): break
        V = V2
    W = span_basis([matvec(N, v) for N in Ns for v in V], n)
    def coord(B):
        # coordinates i with e_i in span(B)
        return [i for i in range(n) if rank(B + [[int(k == i) for k in range(n)]]) == len(B)] if B else []
    CV, CW = coord(V), coord(W)
    suppV = sorted({i for v in V for i in range(n) if v[i]}); suppW = sorted({i for v in W for i in range(n) if v[i]})
    I_ = sorted({i for v in V for i in range(n) if v[i]}); J_ = sorted({i for v in W for i in range(n) if v[i]})
    Jc = [j for j in range(n) if j not in J_]
    coord_comp = all(N[j][i] == 0 for N in Ns for j in Jc for i in I_)
    out_extra = dict(coord_compression_on_supports=coord_comp, I_minus_J=len(set(I_) - set(J_)), designated=sorted(set(I_) - set(J_)), J_minus_I=len(set(J_) - set(I_)),
                     I_cap_J=len(set(I_) & set(J_)))
    return dict(**out_extra, V_coordinate=len(CV) == len(V), W_coordinate=len(CW) == len(W), suppV=len(suppV), suppW=len(suppW),
                IV=CV if len(CV) == len(V) else None, JW=CW if len(CW) == len(W) else None,
                n=n, generic_rank=r, common_right_kernel=len(ckR), common_left_kernel=len(ckL),
                dim_UR=len(UR), dim_UL=len(UL), compression=(len(V), len(W)), is_compression=len(V) > len(W))


if __name__ == "__main__":
    fn = sys.argv[1]; lim = int(sys.argv[2]) if len(sys.argv) > 2 else 99
    for ln, line in enumerate(open(fn)):
        if ln >= lim: break
        d = json.loads(line); fam = Fam(d["family"])
        pmap = {}
        for t in fam.Tset:
            u, w = sorted(t); pmap[u] = w; pmap[w] = u
        if d.get("std_pm"):
            pmap = {u: u ^ 1 for u in range(len(fam.X) + 2)}
        itools.partner = lambda f_, u: pmap[u]
        for x in (d.get("only_x") or fam.X):
            K = [w for w in fam.X if w not in (x, pmap[x])]
            beta = {pair(w, pmap[w]): rnd(rng) for w in K}
            M, hard, cl = M0(fam, x, {w: rnd(rng) for w in K}, beta)
            if det(M): continue
            M2, _, _ = M0(fam, x, {w: rnd(rng) for w in K}, beta)
            if det(M2): continue
            Ns = []
            for w in K:
                Mw, hard, cl = M0(fam, x, {u: int(u == w) for u in K}, beta)
                Sw, pis = schur(Mw, hard, cl); Ns.append(Sw)
            res = analyse(Ns, len(Ns[0]))
            res.update(name=d.get("name"), x=x, pis=pis)
            if res.get('designated'): res['designated_item'] = [list(map(sorted, fam.items[pis[k]])) for k in res['designated']]
            print(json.dumps(res), flush=True)
