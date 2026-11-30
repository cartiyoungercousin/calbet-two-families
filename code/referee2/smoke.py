import random, time, numpy as np
import gf, rlib
rng = random.Random(5)
recs = rlib.stored()
print("stored records", len(recs))
nbad = 0; t0=time.time(); cnt=0
for rec in recs[:400]:
    name, F = rlib.mkfam(rec)
    if not rlib.valid_literal(F): nbad += 1; continue
    if F.m > 25: continue
    phi = rlib.generic_phi(F.X, F.n, rng); Fm = rlib.alt_rand(F.n, rng)
    M1 = rlib.meet_matrix(F, phi, Fm)
    if cnt < 25:
        M2 = rlib.meet_literal(F, phi, Fm)
        assert (M1 == M2).all(), name
    cnt += 1
    r = gf.rank(M1)
    if r != F.m: print("rank deficient", name, r, F.m)
print("invalid", nbad, "checked", cnt, time.time()-t0)
