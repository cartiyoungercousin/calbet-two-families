"""Re-run the L11 search on one core, dump the final family, and re-check it independently:
literal validity (referee-4), m distinct, excess 1, endpoint class, generic det M(G) != 0 (Lemma N for G,
hence independent A-side c-vectors of the original core by Lemma L11)."""
import sys, json, random
sys.argv = [sys.argv[0], "l11", "0", "1", "40"] + sys.argv[1:]
import t4_cover as T
from r5lib import load_cores, Fam, valid, det, meet_literal
from r4lib import generic_phiF
tag = sys.argv[5]
fam = {t: f for t, nm, f in load_cores()}[tag]
items = [(T.tomask(A), T.tomask(B)) for A, B in fam.items]
moves = T.push_moves(items, T.time.time() + 30)
moves += T.l11_moves(items, fam.a, fam.b, T.time.time() + 120, side_req="A")
rng = random.Random(9)
for mv in moves:
    new = mv[-1]
    c = T.classify(new, fam.a, fam.b)
    if c in ("O1", "Qsharp", "R"):
        G = Fam([(T.frommask(A), T.frommask(B)) for A, B in new])
        A_ok = all(sorted(T.frommask(new[i][0])) == sorted(T.frommask(next(
            (S - (1 << mv[1])) | (1 << next(t for t in mv[2] if not S >> t & 1)) if S >> mv[1] & 1 else S
            for S in [items[i][0]]))) for i in range(len(items))) if mv[0] == "l11A" else None
        phi, F = generic_phiF(G, rng)
        print(json.dumps({"tag": tag, "move": mv[0], "y": mv[1], "class": c, "valid": valid(G), "m": G.m,
                          "distinct": len(set(G.items)) == G.m, "N": G.N, "n": G.n, "U==X": G.U == set(G.X),
                          "A_sides_are_pushed_A": A_ok, "generic_detM_G_nonzero": det(meet_literal(G, phi, F)) != 0,
                          "family": [[T.frommask(A), T.frommask(B)] for A, B in new]}))
        break
