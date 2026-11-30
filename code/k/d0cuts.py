"""Theorem-D vertex-cover cuts (agent K).

Fix an orientation x (partner x', P = {x,x'}) and w0 in K = X - P.  Hard classes of P:
  Pi: T = P;  al: x in S, x' in C;  be: x in C, x' in S.
D_0(x,w0) (CALBET_I Thm D) on the hard items of a family: b-arcs Pi->al, be->Pi (label {x',.});
a-arcs labelled exactly {x,w0}: al->be, al->Pi, Pi->be.  b-arcs alone are acyclic.
So if a set R of items meets every a-arc between compatible items (a vertex cover of the
a-arc graph), then for ANY strong-valid family F, D_0 of F - R is acyclic, Theorem D gives
Lemma N for F - R, hence |F - R| <= f.   Cut:  sum_{i not in R} x_i <= f.
Tails of a-arcs: Ta = {al: w0 in A} ∪ {Pi: w0 in S};  heads: Hd = {be: w0 in B} ∪ {Pi: w0 in C};
Ta ∩ Hd = ∅, so a minimum-weight vertex cover is a min s-t cut.
"""
import networkx as nx
from pmlib import pm


def hard_class(it, x):
    xp = x ^ 1
    P = frozenset((x, xp))
    cl = []
    for A, B, t, r in it:
        T = A & B
        if T == P: cl.append("Pi")
        elif x in A and xp in B: cl.append("al")
        elif x in B and xp in A: cl.append("be")
        else: cl.append("o")
    return cl


def a_arcs(it, compat, x, w0, cl):
    """compatible pairs (i,j) with A_i ∩ B_j = {x,w0} and class pattern al->be, al->Pi, Pi->be"""
    W = frozenset((x, w0))
    tails = [i for i in range(len(it)) if cl[i] in ("al", "Pi") and W <= it[i][0]]
    heads = [j for j in range(len(it)) if cl[j] in ("be", "Pi") and W <= it[j][1]]
    out = []
    for i in tails:
        Ai = it[i][0]
        for j in heads:
            if i == j or (cl[i], cl[j]) == ("Pi", "Pi"):
                continue
            if Ai & it[j][1] == W and compat(i, j):
                out.append((i, j))
    return out


def min_vc(arcs, w):
    """min weight vertex cover of bipartite (tails, heads) arcs, weights w; returns (value, set)"""
    G = nx.DiGraph()
    for i, j in arcs:
        G.add_edge("s", ("t", i), capacity=w[i])
        G.add_edge(("t", i), ("h", j), capacity=float("inf"))
        G.add_edge(("h", j), "z", capacity=w[j])
    if not arcs:
        return 0.0, set()
    val, (S, Tset) = nx.minimum_cut(G, "s", "z")
    R = set()
    for i, j in arcs:
        if ("t", i) in Tset: R.add(i)
        if ("h", j) in S: R.add(j)
    return val, R
