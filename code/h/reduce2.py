"""Agent H: extended bound-level reducer = F's reducer (merge, split, SD, XS; leaves m<=1, a<=4, R, O1, U)
plus  Theorem O' leaf (whole family, or SCC blocks each R/U/O/O'),  Theorem P6 (split T-pair),
and Lemma MD_2 (four-part decomposition).  Nodes with |X| = n+1 and U = X are NOT attacked here
(handed to the n+1 agent) and are recorded as 'np1UX'.  Remaining nodes are 'cores2'.
Usage: py reduce2.py IN.jsonl OUT.jsonl [nproc]"""
import os, sys, json, time
HH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HH, "..", "f"))
from fcommon import *
from reduce import merge_all, leaf
from shrinkx import solve_exact
from shrink import apply
from xsplit import potential, sub1, sub2
from battery import thmO_scc
from p6 import p6, recheck
import md


def red(items, a, b, st, depth=0):
    items, a, b = norm_type(items, a, b)
    def L(t): st["leaves"][t] = st["leaves"].get(t, 0) + 1
    lf = leaf(items, a, b)
    if lf: return L(lf)
    items = merge_all(items)
    lf = leaf(items, a, b)
    if lf: return L(lf)
    n = a + b - 2; X = X_of(items); U = U_of(items)
    if pc(X) == n + 1 and U == X:
        st["np1UX"] += 1; return
    sp = splitters(items)
    if sp:
        st["steps"]["split"] += 1; x = sp[0]
        red(sub1(items, x), a - 1, b, st, depth + 1); red(sub2(items, x), a, b - 1, st, depth + 1); return
    r = solve_exact(items)
    if r is not None:
        st["steps"]["shrink"] += 1; F1, F2 = apply(items, *r)
        red(F1, a - 1, b, st, depth + 1); red(F2, a, b - 1, st, depth + 1); return
    r = potential(items, a, b)
    if r is not None:
        st["steps"]["move"] += 1; x, new = r
        red(sub1(new, x), a - 1, b, st, depth + 1); red(sub2(new, x), a, b - 1, st, depth + 1); return
    if thmO_scc(items, n):
        return L("O'")
    P = p6(items)
    if P is not None:
        assert recheck(items, P)
        st["steps"]["P6"] += 1; p, q = elems(P)
        red([(A & ~(1 << p), B & ~(1 << q)) for A, B in items if A & B != P and (A >> p) & 1], a - 1, b - 1, st, depth + 1)
        red([(A & ~(1 << q), B & ~(1 << p)) for A, B in items if A & B != P and (A >> q) & 1], a - 1, b - 1, st, depth + 1)
        return
    parts = md.solve(items, 2)
    if parts is not None:
        assert md.check(parts, a, b, 2)
        st["steps"]["MD2"] += 1
        tp = {0: (a, b - 2), 1: (a - 1, b - 1), 2: (a - 1, b - 1), 3: (a - 2, b)}
        for c, Pt in parts.items():
            red(Pt, *tp[c], st, depth + 1)
        return
    st["cores2"].append(dict(a=a, b=b, m=len(items), excess=pc(X) - n, nonU=pc(X & ~U),
                             items=[[elems(A), elems(B)] for A, B in items]))


def one(args):
    name, a, b, items = args
    st = dict(leaves={}, steps=dict(split=0, shrink=0, move=0, P6=0, MD2=0), cores2=[], np1UX=0)
    t0 = time.time(); red(items, a, b, st)
    return dict(name=name, a=a, b=b, m=len(items), secs=round(time.time() - t0, 1), **st)


if __name__ == "__main__":
    from multiprocessing import Pool
    inp, out = sys.argv[1], sys.argv[2]; npr = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    jobs = []
    for l in open(inp):
        c = json.loads(l)
        if "items" not in c: continue
        jobs.append((c.get("name", "x%d" % len(jobs)), c["a"], c["b"], [(bits(A), bits(B)) for A, B in c["items"]]))
    tot = closed = np1 = 0; steps = {}
    with Pool(npr) as P, open(out, "w") as fo:
        for r in P.imap_unordered(one, jobs):
            fo.write(json.dumps(r) + "\n"); fo.flush()
            tot += 1; closed += (not r["cores2"]) and r["np1UX"] == 0; np1 += r["np1UX"] > 0 and not r["cores2"]
            for k, v in r["steps"].items(): steps[k] = steps.get(k, 0) + v
            if r["cores2"]: print("CORE2", r["name"], [(c["a"], c["b"], c["m"], c["excess"], c["nonU"]) for c in r["cores2"]], flush=True)
    print(dict(families=tot, fully_closed=closed, closed_except_np1UX=np1, with_cores2=tot - closed - np1, steps=steps))
