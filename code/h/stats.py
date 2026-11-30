import os, sys, json
from collections import Counter, defaultdict
HH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HH, "..", "f"))
from fcommon import *
def load_cores(path=os.path.join(HH, "data", "cores_excess.jsonl")):
    out = []
    for l in open(path):
        c = json.loads(l)
        c["it"] = [(bits(A), bits(B)) for A, B in c["items"]]
        out.append(c)
    return out
if __name__ == "__main__":
    cs = load_cores()
    mx = defaultdict(list)
    for c in cs:
        mx[(c["a"], c["b"], c["excess"], c["nonU"])].append(c["m"])
    for k, v in sorted(mx.items()):
        print(k, "count", len(v), "max m", max(v), "f", f_bound(k[0], k[1]))
    # structural stats
    for c in cs[:5]:
        it = c["it"]; X = X_of(it); U = U_of(it)
        Ts = sorted({A & B for A, B in it})
        print(c["name"], c["m"], "X", pc(X), "U", pc(U), "#T", len(Ts), [elems(t) for t in Ts])
        for A, B in it:
            print("   A", elems(A), "B", elems(B), "R", elems(X & ~(A | B)))
