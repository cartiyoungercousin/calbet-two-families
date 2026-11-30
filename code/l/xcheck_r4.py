"""Independent cross-check of generic det M != 0 with referee-4's own code and own field
(r4lib: GF(2^16) mod x^16+x^5+x^3+x^2+1, literal (G3) with n x n minors, own validity test)."""
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "referee4"))
import r4lib as R4
rng = random.Random(77)
for p in sys.argv[1:]:
    recs = [json.loads(l) for l in open(p)]
    recs.sort(key=lambda r: -r["m"])
    r = recs[0] if len(sys.argv) < 99 else recs[0]
    fam = R4.Fam([(A, B) for A, B in r["items"]])
    assert R4.valid(fam)
    ok = False
    for t in range(2):
        phi, F = R4.generic_phiF(fam, rng)
        d = R4.det(R4.meet_literal(fam, phi, F))
        if d:
            ok = True; break
    print(os.path.basename(p), "m", fam.m, "N", fam.N, "r4 valid", True, "r4 det nonzero", ok, flush=True)
