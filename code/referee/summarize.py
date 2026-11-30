"""Summarise t3 jsonl logs: counts of hypotheses met and violations found."""
import sys, json
from collections import Counter

recs = []
for f in sys.argv[1:]:
    for line in open(f):
        line = line.strip()
        if line:
            recs.append(json.loads(line))
c = Counter()
viol = []
for r in recs:
    c["families"] += 1
    if not (r.get("shape") and r.get("valid")):
        c["invalid_or_misshaped_skipped"] += 1
        continue
    c["valid"] += 1
    c["restricted"] += r["restricted"]
    c["nonrestricted"] += not r["restricted"]
    if not r["bound_ok"]:
        viol.append((r["name"], "BOUND"))
    if r["G4_T_cross_terms"]:
        viol.append((r["name"], "G4"))
    if not r["rankM_le_g"]:
        viol.append((r["name"], "rankM>g"))
    c["LemmaN_fullrank"] += r["rankM"] == r["m"]
    if r["rankM"] != r["m"]:
        viol.append((r["name"], f"M rank {r['rankM']} < m {r['m']} (Lemma N evidence fails?)"))
    c["U_hyp"] += r["thmU_hyp"]
    c["Ustar_hyp"] += r["thmUstar_hyp"]
    if r["thmUstar_hyp"]:
        u = r["thmU_construction"]
        if not (u["gram_ok"] and u["diagonal"] and u["nonsingular"]):
            viol.append((r["name"], f"U construction {u}"))
    if not r["C1_support_ok"]:
        viol.append((r["name"], "C1 support"))
    if not r["rankMprime_le_g"]:
        viol.append((r["name"], "rankM'>g"))
    c["C1_hyp"] += r["C1_hyp"]
    if r["C1_hyp"] and not r.get("C1_det_nonzero"):
        viol.append((r["name"], "C1 det zero"))
    o = r["O"]
    c["K_tested"] += o["K_tested"]
    for key in ["Op_support_viol", "L_superset_viol", "L_diag_exact_viol", "Op_det_zero", "O3_det_zero"]:
        if o[key]:
            viol.append((r["name"], key, o[key]))
    c["Op_hyp_(family,K)"] += o["Op_hyp"]
    c["O3_hyp_(family,K)"] += o["O3_hyp"]
    c["families_with_Op_K"] += o["Op_hyp"] > 0
    c["families_with_O3_K"] += o["O3_hyp"] > 0
    c["families_with_nonsingular_N_K"] += o["N_K_nonsingular"] > 0
    if "O1_hyp_holds" in r:
        c["O1_applicable"] += 1
        if not r["O1_hyp_holds"]:
            viol.append((r["name"], "O1 hypothesis failed"))
print(json.dumps(dict(c), indent=1))
print("violations:", len(viol))
for v in viol[:40]:
    print(" ", v)
