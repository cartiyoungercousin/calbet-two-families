"""Item K: Conjecture K (|Pi_P| = 1: D'(x) or D'(x') holds) -- own exact encoding and own checks.

  py t2_conjK.py encode-test seed secs   validate the parity criterion against numeric det M_0
  py t2_conjK.py search a b [solver]     exact search over ALL p with T_p = P = {0,1} (no orbit
                                         reduction), both orientations failing generically
  py t2_conjK.py refute                  re-derive the agents' refuting configurations

Criterion (re-derived by hand from the Schur form, CALBET_K 2.1-2.2): with Pi = {p},
S^x = sum_w a'_w (1 + sum_{excursions e with x-label w} mu_e), mu_e a Laurent monomial in beta.
det M_0(x) == 0 generically  <=>  for all (w, mu): #{e : label w, monomial mu} = [mu = 1] mod 2.
"""
import sys, time, json, random
from collections import defaultdict
from r5lib import *


def reduce_mono(num, den):
    num = list(num)
    den = list(den)
    for q in list(num):
        if q in den:
            den.remove(q)
            num.remove(q)
    return (tuple(sorted(tuple(sorted(q)) for q in num)), tuple(sorted(tuple(sorted(q)) for q in den)))


def terms(p, cand, x, N):
    """list of (key, lits) with lits a tuple of candidate indices (1 or 2) whose AND gives the term."""
    xp = x ^ 1
    Ap, Bp = p
    cl = classes_pm(cand, x)
    Q = lambda u: fs(u, u ^ 1)
    bin_in = {}   # alpha_j: p -> alpha_j b-arc u
    bout = {}     # beta_l: beta_l -> p b-arc u
    out = []
    for j, (A, B) in enumerate(cand):
        if cl[j] == "al":
            W = Ap & B
            if len(W) == 2:
                assert xp in W
                (u,) = W - {xp}
                bin_in[j] = u
                W2 = A & Bp
                if len(W2) == 2:
                    assert x in W2
                    (v,) = W2 - {x}
                    out.append(((v, reduce_mono([Q(u)], [A & B])), (j,)))
        elif cl[j] == "be":
            W = A & Bp
            if len(W) == 2:
                assert xp in W
                (u,) = W - {xp}
                bout[j] = u
                W2 = Ap & B
                if len(W2) == 2:
                    assert x in W2
                    (v,) = W2 - {x}
                    out.append(((v, reduce_mono([Q(u)], [A & B])), (j,)))
        else:
            raise ValueError("class o or Pi in candidate list")
    for j, u in bin_in.items():
        Aj, Bj = cand[j]
        for l, u2 in bout.items():
            Al, Bl = cand[l]
            W = Aj & Bl
            if len(W) == 2:
                assert x in W
                (w,) = W - {x}
                out.append(((w, reduce_mono([Q(u), Q(u2)], [Aj & Bj, Al & Bl])), (j, l)))
    return out


def fail_system(p, cand, x, N):
    """dict key -> (list of lit-tuples, required parity)"""
    P = fs(x, x ^ 1)
    K = [w for w in range(N) if w not in P]
    sys_ = defaultdict(list)
    for key, lits in terms(p, cand, x, N):
        sys_[key].append(lits)
    one = ((), ())
    for w in K:
        sys_[(w, one)]  # ensure present
    return {k: (v, 1 if k[1] == one else 0) for k, v in sys_.items()}


def eval_system(system, chosen):
    for k, (lits, par) in system.items():
        s = 0
        for L in lits:
            if all(c in chosen for c in L):
                s ^= 1
        if s != par:
            return False
    return True


def numeric_fail(cfg, x, N, rng, draws=4):
    P = fs(x, x ^ 1)
    for _ in range(draws):
        ap, beta = rand_ab(N, P, rng)
        if det(M0_own(cfg, x, ap, beta, N)[0]):
            return False
    return True


# ------------------------------------------------------------------ encode test
def encode_test(seed, secs):
    rng = random.Random(seed)
    t0 = time.time()
    st = defaultdict(int)
    while time.time() - t0 < secs:
        a, b = rng.choice([(4, 5), (5, 6), (4, 7), (3, 6)])
        N = a + b - 1
        cand_all = pm_candidates(a, b, N)
        P = fs(0, 1)
        # biased: few items, many alpha/beta of P
        def key(t, r):
            A, B = t
            if (A & B) == P:
                return r.random()
            if (0 in A and 1 in B and 1 not in A and 0 not in B) or (1 in A and 0 in B and 0 not in A and 1 not in B):
                return 1 + r.random()
            return 5
        items = greedy_pm(a, b, rng, cand=cand_all, order_key=key, mmax=rng.randrange(3, 14))
        cl = classes_pm(items, 0)
        Pis = [i for i in range(len(items)) if cl[i] == "Pi"]
        if not Pis:
            continue
        p = items[Pis[0]]
        ab = [items[i] for i in range(len(items)) if cl[i] in ("al", "be")]
        # random sub-configurations
        for _ in range(6):
            sub = [it for it in ab if rng.random() < 0.7]
            cfg = [p] + sub
            for x in (0, 1):
                sysx = fail_system(p, sub, x, N)
                pred = eval_system(sysx, set(range(len(sub))))
                num = numeric_fail(cfg, x, N, rng)
                st[("agree" if pred == num else "DISAGREE", pred)] += 1
    print({str(k): v for k, v in st.items()})


# ------------------------------------------------------------------ exact search
def search(a, b, solver="cadical", only_p=None, logf=None):
    N = a + b - 1
    PMset = set(pm_of(N))
    P = fs(0, 1)
    allc = pm_candidates(a, b, N)
    ps = [it for it in allc if (it[0] & it[1]) == P]
    res = []
    solver0 = solver
    for pi, p in enumerate(ps):
        solver = solver0
        if only_p is not None and pi not in only_p:
            continue
        t0 = time.time()
        cand = [it for it in allc if classes_pm([it], 0)[0] in ("al", "be")
                and strong_ok(p[0], p[1], it[0], it[1], PMset)]
        nc = len(cand)
        conf = []
        for i in range(nc):
            for j in range(i + 1, nc):
                if not strong_ok(cand[i][0], cand[i][1], cand[j][0], cand[j][1], PMset):
                    conf.append((i, j))
        systems = [fail_system(p, cand, 0, N), fail_system(p, cand, 1, N)]
        if solver.endswith("1"):
            systems = systems[:1]
            solver = solver[:-1]
        if solver == "cadical":
            status, sol = solve_sat(nc, conf, systems)
        else:
            status, sol = solve_cp(nc, conf, systems)
        rec = {"p": [sorted(p[0]), sorted(p[1])], "n_cand": nc, "status": status,
               "secs": round(time.time() - t0, 1)}
        if sol is not None:
            cfg = [p] + [cand[i] for i in sol]
            rng = random.Random(7)
            rec["sol"] = [[sorted(A), sorted(B)] for A, B in cfg]
            rec["check_strong_valid"] = strong_valid(cfg, PMset)
            rec["check_numeric_fail_x"] = numeric_fail(cfg, 0, N, rng, 6)
            rec["check_numeric_fail_xp"] = numeric_fail(cfg, 1, N, rng, 6)
        res.append(rec)
        if logf:
            logf.write(json.dumps(rec) + "\n")
            logf.flush()
    return res


def solve_sat(nc, conf, systems):
    from pysat.solvers import Cadical153
    top = [nc]
    def new():
        top[0] += 1
        return top[0]
    cls = []
    for i, j in conf:
        cls.append([-(i + 1), -(j + 1)])
    andv = {}
    def lit_of(L):
        if len(L) == 1:
            return L[0] + 1
        key = tuple(sorted(L))
        if key not in andv:
            v = new()
            a_, b_ = key[0] + 1, key[1] + 1
            cls.extend([[-v, a_], [-v, b_], [v, -a_, -b_]])
            andv[key] = v
        return andv[key]
    for system in systems:
        for k, (lits, par) in system.items():
            ls = [lit_of(L) for L in lits]
            if not ls:
                if par == 1:
                    return "INFEASIBLE(trivial)", None
                continue
            # chain xor: s_1 = l_1, s_k = s_{k-1} xor l_k, require s_last = par
            s = ls[0]
            for l in ls[1:]:
                t = new()
                cls.extend([[-t, s, l], [-t, -s, -l], [t, -s, l], [t, s, -l]])
                s = t
            cls.append([s] if par else [-s])
    with Cadical153(bootstrap_with=cls) as S:
        ok = S.solve()
        if not ok:
            return "INFEASIBLE", None
        model = set(v for v in S.get_model() if v > 0)
        return "FEASIBLE", [i for i in range(nc) if (i + 1) in model]


def solve_cp(nc, conf, systems):
    from ortools.sat.python import cp_model
    md = cp_model.CpModel()
    xs = [md.NewBoolVar("x%d" % i) for i in range(nc)]
    for i, j in conf:
        md.AddBoolOr([xs[i].Not(), xs[j].Not()])
    andv = {}
    def lit_of(L):
        if len(L) == 1:
            return xs[L[0]]
        key = tuple(sorted(L))
        if key not in andv:
            v = md.NewBoolVar("")
            md.AddBoolAnd([xs[key[0]], xs[key[1]]]).OnlyEnforceIf(v)
            md.AddBoolOr([xs[key[0]].Not(), xs[key[1]].Not()]).OnlyEnforceIf(v.Not())
            andv[key] = v
        return andv[key]
    for system in systems:
        for k, (lits, par) in system.items():
            ls = [lit_of(L) for L in lits]
            if not ls:
                if par:
                    return "INFEASIBLE(trivial)", None
                continue
            if par:
                md.AddBoolXOr(ls)
            else:
                md.AddBoolXOr(ls + [md.NewConstant(1)])
    s = cp_model.CpSolver()
    s.parameters.num_workers = 2
    s.parameters.max_time_in_seconds = 150
    r = s.Solve(md)
    if r == cp_model.INFEASIBLE:
        return "INFEASIBLE", None
    if r in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return "FEASIBLE", [i for i in range(nc) if s.Value(xs[i])]
    return "UNKNOWN", None


# ------------------------------------------------------------------ refutations
def refute():
    rng = random.Random(11)
    out = []
    cfgs = []
    for fn, a, b in (("k/logs/conjK_5_8_cpsat_gen.json", 5, 8), ("k/logs/conjK_5_8_sat_gen.json", 5, 8),
                     ("k/logs/conjK_6_7_cpsat_gen.json", 6, 7), ("k/logs/conjK_6_7_sat_gen.json", 6, 7)):
        for k, rec in enumerate(json.load(open(os.path.join(CAL, fn)))):
            if rec.get("sol"):
                p = (frozenset(rec["p"][0]), frozenset(rec["p"][1]))
                cfg = [p] + [(frozenset(A), frozenset(B)) for A, B in rec["sol"]]
                cfgs.append(("%s#%d" % (fn.split("/")[-1], k), a, b, cfg))
    for name, a, b, cfg in cfgs:
        N = a + b - 1
        PMset = set(pm_of(N))
        r = {"name": name, "m": len(cfg)}
        r["strong_valid"] = strong_valid(cfg, PMset)
        r["sizes_ok"] = all(len(A) == a and len(B) == b for A, B in cfg)
        cl = classes_pm(cfg, 0)
        r["Pi_count"] = cl.count("Pi")
        r["all_hard"] = all(c != "o" for c in cl)
        for x in (0, 1):
            r["M0_zero_x%d" % x] = numeric_fail(cfg, x, N, rng, 8)
            # own H(h_eps) eps-polynomial and literal (G3) eps-polynomial
            ap, beta = rand_ab(N, fs(0, 1), rng)
            polH = eps_poly(lambda e: det(H_own(cfg, h_eps_own(N, x, e, ap, beta))), len(cfg), rng)
            v = [rnd(rng) for _ in range(N)]
            polL = eps_poly(lambda e: literal_det_from_h(cfg, N, h_eps_own(N, x, e, ap, beta), rng, v),
                            len(cfg), rng)
            r["Heps_low_x%d" % x] = low_order(polH)
            r["lit_low_x%d" % x] = low_order(polL)
            r["parity_system_x%d" % x] = eval_system(fail_system(cfg[0], cfg[1:], x, N), set(range(len(cfg) - 1)))
        # generic literal det M of the configuration (bound not at stake)
        fam = Fam(cfg)
        phi = {u: [rnd(rng) for _ in range(fam.n)] for u in range(N)}
        F = [[0] * fam.n for _ in range(fam.n)]
        for i in range(fam.n):
            for j in range(i + 1, fam.n):
                F[i][j] = F[j][i] = rnd(rng)
        r["generic_detM_nonzero"] = det(meet_literal(fam, phi, F)) != 0
        out.append(r)
        print(json.dumps(r))
    return out


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "encode-test":
        encode_test(int(sys.argv[2]), float(sys.argv[3]))
    elif mode == "search":
        a, b = int(sys.argv[2]), int(sys.argv[3])
        solver = sys.argv[4] if len(sys.argv) > 4 else "cadical"
        only = None
        if len(sys.argv) > 6:
            only = set(range(int(sys.argv[5]), int(sys.argv[6])))
        tag = "logs/t2_search_%d_%d_%s%s.jsonl" % (a, b, solver, "" if only is None else "_%s_%s" % (sys.argv[5], sys.argv[6]))
        with open(tag, "w") as fh:
            res = search(a, b, solver, only, fh)
        from collections import Counter
        print(Counter(r["status"] for r in res), "secs", sum(r["secs"] for r in res))
        for r in res:
            if r.get("sol"):
                print("feasible p", r["p"], "m", len(r["sol"]), r["check_strong_valid"],
                      r["check_numeric_fail_x"], r["check_numeric_fail_xp"])
    elif mode == "refute":
        refute()
