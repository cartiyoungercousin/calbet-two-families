"""Test Conjecture D' (det M_0(x) != 0 for each orientation x) and generic Lemma N (det H(h) != 0,
h generic in the cycle space) on families in a jsonl file.  Uses the referee-4 implementation.
usage: dtest.py file.jsonl [draws] [limit]"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam, det, rnd, valid, f_ab
from itools import M0, H_matrix, random_cycle_space, partner, classes, pair

fn = sys.argv[1]; draws = int(sys.argv[2]) if len(sys.argv) > 2 else 3
lim = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
rng = random.Random(11)
tot = dict(fams=0, orient=0, x_ok=0, fam_all=0, fam_some=0, lemmaN=0)
for ln, line in enumerate(open(fn)):
    if ln >= lim:
        break
    d = json.loads(line)
    fam = Fam(d["family"], d["name"])
    assert valid(fam)
    tot["fams"] += 1
    good = []
    for x in fam.X:
        xp = partner(fam, x)
        K = [w for w in fam.X if w not in (x, xp)]
        ok = False
        for _ in range(draws):
            ap = {w: rnd(rng) for w in K}
            beta = {pair(w, partner(fam, w)): rnd(rng) for w in K}
            M, hard, cl = M0(fam, x, ap, beta)
            if det(M):
                ok = True; break
        good.append(ok)
    tot["orient"] += len(good); tot["x_ok"] += sum(good)
    tot["fam_all"] += all(good); tot["fam_some"] += any(good)
    h = random_cycle_space(fam.X, rng)
    ln_ok = det(H_matrix(fam, h)) != 0
    tot["lemmaN"] += ln_ok
    print(json.dumps(dict(name=d["name"], m=fam.m, f=f_ab(fam.a, fam.b), bad_x=[x for x, g in zip(fam.X, good) if not g], lemmaN=ln_ok)), flush=True)
print("TOTAL", json.dumps(tot))
