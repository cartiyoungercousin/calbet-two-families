"""Re-check a single perfect-matching family of the t5 sample with fresh randomness (Schwartz-Zippel)."""
import sys, random, json
sys.argv = ["t5_pm.py", "none", "99"]
import t5_pm, rlib
fams = [rlib.mkfam(r) for r in rlib.load_jsonl("d/logs/pm_4_7.jsonl") if r[0].endswith("#2304")]
name, F = fams[0]
outs = []
for s in range(10):
    t5_pm.rng.seed(1000 + s)
    for mu in t5_pm.perfect_matchings(F.X, set(F.Tset)):
        if t5_pm.topo(F.m, t5_pm.mu_arcs(F, mu)) is not None:
            break
    r = t5_pm.construct(F, mu)
    outs.append((r["abc"], r.get("tri"), r.get("diag"), r.get("full")))
print(name, outs)
