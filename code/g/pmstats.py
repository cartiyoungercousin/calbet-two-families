"""PM coverage of the proved sub-criteria (CALBET_G.md section 3):
 Q#+ (pivot x, G_K on T_K + free pairs of K): for PM it holds iff some x' has a pair {x',s},
      s != partner, labelling no arc (Z_x is empty for PM);
 C0  : cycle criterion with E = free pairs only (no labelled edge needed);
 C   : cycle criterion (from logs/cyccrit_pm.jsonl), number of labelled edges used.
Usage: py pmstats.py [certlog set ...]"""
import sys
import json
from collections import Counter
from gcommon import load_set, S, elems

cert = {}
LOG = sys.argv[1] if len(sys.argv) > 1 else "logs/cyccrit_pm.jsonl"
SETS = sys.argv[2:] or ["pm", "cex", "pmnodisj"]
for l in open(LOG):
    r = json.loads(l); cert[r["name"]] = r
c = Counter(); nl = Counter()
for which in SETS:
    for name, items, a, b in load_set(which):
        s = S(items)
        partner = {}
        for T in s.Ts:
            p, q = elems(T); partner[p] = q; partner[q] = p
        qplus = any(((1 << u) | (1 << w)) not in s.lab for u in range(s.N) for w in range(s.N)
                    if w != u and w != partner[u])
        r = cert[name]
        if not qplus:
            E = [sum(1 << u for u in e) for e in r.get("E_lab", [])]
            cov = 0; disj = True
            for e in E:
                disj &= not (cov & e); cov |= e
            c[("saturated", "good_disjoint_mu" if disj and cov == (1 << s.N) - 1 else "other")] += 1
        c[("Q#+" if qplus else "noQ#+", "C" if r["status"] == "OK" else r["status"])] += 1
        nl[(qplus, r.get("nE_lab"))] += 1
print(dict(c)); print(sorted(nl.items(), key=str))
