"""Agent F: shared helpers.  Families are lists of (A, B) bitmasks (as in agents C-E)."""
import os, sys, json
from itertools import combinations
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "e"))
from ecommon import load, info, check_valid, _jsonl        # noqa: E402
sys.path.insert(0, os.path.join(HERE, "..", "referee"))
import rfam                                                  # noqa: E402
from rfam import pc, elems, bits, Fam, f_bound, g_alt        # noqa: E402


def U_of(items):
    u = 0
    for A, B in items:
        u |= A & B
    return u


def X_of(items):
    x = 0
    for A, B in items:
        x |= A | B
    return x


def badfn(items):
    Ts = {A & B for A, B in items}
    return rfam.forbidden_test(Ts, U_of(items))


def valid(items):
    return rfam.valid_fast(Fam(items))


def splitters(items):
    allY = X_of(items)
    for A, B in items:
        allY &= (A | B)
    return elems(allY & ~U_of(items))


def transpose(items):
    return [(B, A) for A, B in items]


def norm_type(items, a, b):
    """return (items, a, b) with a <= b (transpose if needed)."""
    if a > b:
        return transpose(items), b, a
    return items, a, b


def load_json_list(path, tag):
    d = json.load(open(path))
    if isinstance(d, dict):
        d = d.get("families", [d])
    out = []
    for t, r in enumerate(d):
        fam = r["family"] if isinstance(r, dict) else r
        items = [(bits(A), bits(B)) for A, B in fam]
        out.append((f"{tag}#{t}", pc(items[0][0]), pc(items[0][1]), items))
    return out


def load_any(which, limit=None):
    E = os.path.join(HERE, "..", "e", "data")
    if which == "stress_exceed":
        return load_json_list(os.path.join(E, "stress_exceed.json"), "stress_exceed")
    if which == "hard_stress":
        return load_json_list(os.path.join(E, "hard_stress_6_6.json"), "hard_stress_6_6")
    if which == "pm_nodisj":
        return load_json_list(os.path.join(E, "pm_no_disjoint_mu.json"), "pm_no_disjoint_mu")
    if which == "stress_near":
        return _jsonl(os.path.join(E, "stress_near_sample.jsonl"), "stress_near", limit)
    return load(which, limit)
