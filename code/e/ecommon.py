"""Agent E: shared loader for every family set used by agents B-D, plus small helpers.
Families are (name, a, b, items) with items a list of (A, B) bitmasks."""
import os, sys, json, glob
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "..", "d")
sys.path.insert(0, os.path.join(HERE, "..", "referee"))
sys.path.insert(0, D)
import rfam
from rfam import pc, elems, bits, Fam, f_bound, g_alt


def _jsonl(path, tag, limit=None):
    out = []
    for t, l in enumerate(open(path)):
        if limit is not None and t >= limit:
            break
        r = json.loads(l)
        out.append((f"{tag}#{t}", r["a"], r["b"], [(bits(A), bits(B)) for A, B in r["family"]]))
    return out


def load(which, limit=None):
    """which: 'stored' | 'hard' | 'np1' | 'pm' | 'cex' | 'referee' | path.jsonl"""
    if which == "stored":
        import t3_theorems
        return t3_theorems.load_stored()
    if which == "referee":
        import t3_theorems
        return list(t3_theorems.generated(1))
    if which == "cex":
        d = json.load(open(os.path.join(D, "data", "n1_counterexamples.json")))
        fl = d["families"] if isinstance(d, dict) else d
        return [(f"n1cex#{t}", r["a"], r["b"], [(bits(A), bits(B)) for A, B in r["family"]]) for t, r in enumerate(fl)]
    if which in ("hard", "np1", "pm"):
        pat = {"hard": "hard_*.jsonl", "np1": "np1_*.jsonl", "pm": "pm_*.jsonl"}[which]
        out = []
        for p in sorted(glob.glob(os.path.join(D, "logs", pat))):
            out += _jsonl(p, os.path.basename(p), limit)
        return out
    return _jsonl(which, os.path.basename(which), limit)


def info(items):
    F = Fam(items)
    return F, F.X(), F.U(), F.Tset()


def check_valid(items):
    return rfam.valid(Fam(items))
