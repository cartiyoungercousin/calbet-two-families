"""Agent F: certify every core NOT handled by Criterion P (odd |X| = n+1, U = X) with agent E's
Proposition E solver (end-to-end meet-matrix check over GF(2^16)); PM cores fall back to E's Theorem E-PM
construction (good disjoint mu).  Usage: py certify_cores.py OUT.jsonl reduce_*.jsonl"""
import sys, json, random, time
from fcommon import *
sys.path.insert(0, os.path.join(HERE, "..", "d"))
import propE, pm_mu, pm_construct


def one(job):
    name, a, b, items, kind = job
    rng = random.Random(hash(name) & 0xffff)
    t0 = time.time()
    r = propE.solve(items, a, b, rng, budget_s=30.0)
    rec = dict(name=name, a=a, b=b, m=len(items), kind=kind, propE=bool(r.get("ok")), d=r.get("d"))
    if not r.get("ok") and kind == "pm":
        Ts = {A & B for A, B in items}
        lab = {}
        for i, (A, _) in enumerate(items):
            for j, (_, B) in enumerate(items):
                if i != j and pc(A & B) == 2: lab.setdefault(A & B, []).append((i, j))
        mus = []
        for mu in pm_mu.matchings(elems(X_of(items)), Ts):
            if pm_mu.acyclic(len(items), [ij for e in mu for ij in lab.get(e, [])]):
                mus.append(mu)
                if len(mus) >= 20: break
        for mu in mus:
            c = pm_construct.certificate(items, a, b, mu, rng)
            if c["tri"] and c["det"]:
                rec["pm"] = True; rec["d"] = c["d"]; break
    rec["ok"] = rec["propE"] or rec.get("pm", False)
    rec["secs"] = round(time.time() - t0, 1)
    return rec


if __name__ == "__main__":
    from multiprocessing import Pool
    out = open(sys.argv[1], "w"); jobs = []
    seen = set()
    for path in sys.argv[2:]:
        for l in open(path):
            r = json.loads(l)
            for t, c in enumerate(r["cores"]):
                n = c["a"] + c["b"] - 2
                if c["nonU"] == 0 and c["excess"] == 1 and (n + 1) % 2 == 1:
                    continue   # Criterion P
                items = [(bits(A), bits(B)) for A, B in c["items"]]
                key = tuple(sorted(items))
                if key in seen: continue
                seen.add(key)
                Ts = {A & B for A, B in items}
                kind = "pm" if (c["nonU"] == 0 and c["excess"] == 1 and 2 * len(Ts) == n + 1) else \
                       ("UX" if c["nonU"] == 0 else "nonU")
                jobs.append((f"{r['name']}/core{t}", c["a"], c["b"], items, kind))
    # PM cores are certified by agent E (Theorem E-PM, CALBET_E section 4); here: all nonU / excess>=2 cores
    # and a deterministic sample of the even non-PM |X| = n+1 cores.
    rs = random.Random(5)
    lim = int(os.environ.get("CORE_LIMIT", "400"))
    big = [j for j in jobs if j[4] == "UX" and pc(X_of(j[3])) == j[1] + j[2] - 1]
    rest = [j for j in jobs if j[4] == "nonU" or (j[4] == "UX" and pc(X_of(j[3])) != j[1] + j[2] - 1)]
    pmj = [j for j in jobs if j[4] == "pm"]
    jobs = rest + rs.sample(big, min(lim, len(big))) + rs.sample(pmj, min(50, len(pmj)))
    print("jobs", len(rest), "excess>=2 or nonU;", min(lim, len(big)), "even non-PM sample of", len(big),
          "; 50 PM sample of", len(pmj), flush=True)
    agg = {}
    with Pool(11) as P:
        for rec in P.imap_unordered(one, jobs):
            out.write(json.dumps(rec) + "\n"); out.flush()
            k = (rec["kind"], rec["ok"]); agg[k] = agg.get(k, 0) + 1
    print(len(jobs), agg)
