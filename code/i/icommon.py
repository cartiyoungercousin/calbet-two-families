"""Agent I: helpers for saturated perfect-matching (PM) families (CALBET_I.md).
|X| = n+1 = 2t, U = X, T-graph a perfect matching, every non-T pair labels an arc."""
import os, sys, json
from itertools import combinations
IHERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(IHERE, "..", "g"))
from gcommon import *          # noqa: F401,F403  (S, load_set, elems, bits, pc, is_acyclic, ...)
import gcommon
HERE = IHERE

SAT = os.path.join(IHERE, "data", "sat.jsonl")


def partner_map(s):
    pm = {}
    for T in s.Ts:
        p, q = elems(T); pm[p] = q; pm[q] = p
    return pm


def is_pm(s):
    cov = 0
    for T in s.Ts:
        if cov & T:
            return False
        cov |= T
    return cov == s.X


def nonT_pairs(s):
    return [(1 << u) | (1 << w) for u, w in combinations(range(s.N), 2) if ((1 << u) | (1 << w)) not in s.Ts]


def saturated(s):
    return all(e in s.lab for e in nonT_pairs(s))


def load_sat(limit=None):
    out = []
    for t, l in enumerate(open(SAT)):
        if limit is not None and t >= limit:
            break
        r = json.loads(l)
        out.append((r["name"], [(bits(A), bits(B)) for A, B in r["family"]], r["a"], r["b"]))
    return out


def pms_avoiding(N, forbid):
    """all perfect matchings of K_N (lists of pair masks) avoiding the masks in forbid."""
    res = []
    def rec(free, cur):
        if not free:
            res.append(list(cur)); return
        u = (free & -free).bit_length() - 1
        rest = free & ~(1 << u)
        x = rest
        while x:
            w = (x & -x).bit_length() - 1; x &= x - 1
            e = (1 << u) | (1 << w)
            if e in forbid:
                continue
            cur.append(e); rec(rest & ~(1 << w), cur); cur.pop()
    rec((1 << N) - 1, [])
    return res


def good_mu(s, mu):
    arcs = [ij for e in mu for ij in s.lab.get(e, [])]
    return is_acyclic(s.m, arcs)
