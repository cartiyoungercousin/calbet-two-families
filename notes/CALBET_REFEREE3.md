# Referee report, round 3: Calbet two-families conjecture (CALBET_G, external P6, CALBET_H, the chain)

This is an independent adversarial pass. Every proof was re-derived by hand before any code was run.
The checker in `compute/calbet/referee3/` is new code: its own GF(2^16) arithmetic (x^16+x^12+x^3+x+1,
primitivity checked), its own literal validity test (all k), its own literal (G3) meet matrix, its own
(G, v) → (φ, F) construction, its own Q♯ / Q♯⁺ / Theorem C certificates (built from the statements,
not from the agents' code) and its own exhaustive enumerator. It imports none of the agents' code and
reads only their data files. Logs are in `compute/calbet/referee3/logs/` and use relative names only.

A random GF(2^16) evaluation that gave 0 was always re-drawn before being reported. No re-draw was ever
needed for a certificate in this round.

## Verdicts

| # | item | verdict |
|---|---|---|
| 1 | Theorem Q♯ (with Lemmas 1–3) | **VERIFIED** |
| 2 | Theorem C, and its containment of E's Theorem E-PM | **VERIFIED** |
| 3 | Perfect-matching partial result (Theorem Q♯⁺, a free pair exists) | **VERIFIED** |
| 4 | External Theorem P6 and f(a,b) = C(n−2,a−2) + 2f(a−1,b−1) | **VERIFIED** |
| 5 | The logical chain | **GAP** — exactly two holes, listed in §5. The coordinator's reading of the \|X\| ≥ n+2 case is **not** what is proved |
| 6 | Agent H: Theorem H1, Lemma MD_k (and the Pascal inequality), Lemma M | **VERIFIED** (Lemma M: VERIFIED WITH FIXES, wording) |

No statement was found FALSE. No family in any data set or in my own enumerations fails any proved
certificate, and none exceeds f.

---

## 1. Theorem Q♯ — VERIFIED

### 1.1 Lemma 1 (the n+1 formula)

**Hand check.**
- *Off-diagonal sizes.* |A_i∩B_j| ≥ a+b−(n+1) = 1. A singleton is a point of U = X, hence in ↓𝒯. So
  validity forces |A_i∩B_j| ≥ 2 for i ≠ j.
- *Terms of (G3).* A term Q with (A_i\Q)∩B_j ≠ ∅ has a repeated column, so it is 0. Hence Q ⊇ W := A_i∩B_j.
  - |W| ≥ 3: no Q survives, so M_ij = 0.
  - |W| = 2: Q = W, and (A_i\W) ∪ B_j = A_i ∪ B_j, of size a+b−2 = n. This is X − r_ij.
  - Diagonal: Q = T_i and Y_i = X − r_i.
- *Minors.* For φ of size n × (n+1) and rank n, the vector of maximal minors (r ↦ det φ(X−r)) lies in
  ker φ. Expanding an (n+1)×(n+1) determinant with a repeated row gives this, and there are no signs in
  characteristic 2. The vector is nonzero, so it equals c·v with c ≠ 0.
- *Converse.* Gv = 0 and G alternating give G(v,·) = 0. So G descends to K^X/⟨v⟩. The explicit (φ, F) of
  step 5 is right: F(φu₀, φw) = v_{u₀}⁻¹ Σ_{u≠u₀} v_u G(u,w) = G(u₀,w), using Gv = 0 in characteristic 2.

**Computed** (`t1_lemma1.py`, `logs/t1_lemma1.out`). 35 families (np1, pm, the 4 N1 counterexamples and
E's exception), both directions:
- generic (φ, F), with v computed as a null vector (not by Cramer);
- a random (G, v) with Gv = 0, built without any φ, then my own (φ, F). That construction asserts
  φv = 0, rank φ = n and φᵀFφ = G.

Result: literal M = c·[G(W)v(r)] in **79 644 / 79 644** entries, and no off-diagonal intersection of size
< 2. Every later certificate check also builds M literally on a sample (§1.4).

### 1.2 Lemma 2 (block factorisation) and Lemma 3 (reachable q)

**Lemma 2.**
- Gv = 0 holds identically: row u gives q_u + q_u = 0, and row x gives pᵀG_K p = 0.
- An arc with x ∉ W has W ⊆ K and W ∉ 𝒯, so G_K(W) = 0.
- A vertex on a cycle of the support digraph has x ∈ A_i (it has an out-arc) and x ∈ B_i (it has an
  in-arc), so i ∈ I_x. The determinant therefore factors as Π_{i∉I_x} M_ii · det M[I_x].
- For i ∉ I_x, T_i ⊆ K and M_ii = g_{T_i}·v(r_i) is a nonzero monomial.
- Inside I_x, x ∈ A_i and x ∈ B_j, so the entry is q_w·p_r with r ≠ x.
- Because the two factors are separate polynomials in (G_K, p), specialising the second one alone is
  legitimate.

**Lemma 3.**
- q̃_u = Σ_{e∋u} h_e with h_e = g_e p_u p_w, which is a bijection g ↔ h when all p_u ≠ 0.
- The image of the vertex–edge incidence map is (ker δ)^⊥, and ker δ is the functions constant on
  components. This holds over any field for the standard form. In characteristic 2 no sign or
  bipartiteness issue arises.
- Isolated vertices of H are components of size 1, and on them q̃ must vanish. The proof handles this
  correctly: such a component, if it is a T-neighbour of x, makes Q♯(x) fail.

### 1.3 The pivot and the cases

- *Z_x ∩ N(x) = ∅.* {x, w} with w ∈ N(x) is a T-pair, so it is invalid as a cross intersection.
- *The three component types.* All are correct.
  - When |C∩N(x)| ≥ 2: over GF(2) with three neighbours the "last value = sum" choice can be forced to
    0, but over an infinite field it cannot. My code draws until the sum is nonzero.
  - When C∩N(x) = {y}: the pair q̃_y = q̃_u = 1 has sum 0, and u ∉ Z_x, so q vanishes on Z_x.
- *Block diagonal.* Every nonzero off-diagonal entry of M[I_x] is q_w p_r with w ∈ Z_x, hence 0. Each
  diagonal entry q_{y_i} p_{r_i} is nonzero.
- *Non-cut vertices.*
  - If deg x ≥ 2, all of N(x) lies in the single component Γ − x, and the hypothesis is vacuous.
  - If deg x = 1, every item of I_x has T = {x, y}. Then A_i∩B_j ⊇ {x, y} for i, j ∈ I_x, and equality
    is invalid, so I_x has no arcs and Z_x = ∅. Γ − x then needs only one point besides y, which
    |Γ| ≥ 3 gives. "deg y ≥ 2" is more than is used.
  - A leaf of a spanning tree of Γ is a non-cut vertex.
- *The perfect-matching exclusion.* U = X means there are no isolated T-vertices. So "no component with
  ≥ 3 vertices" is exactly "𝒯 is a perfect matching", which forces |X| even.
- **Observation (not in the note).** |X| = n+1 = a+b−1 is even iff a+b is odd. So the perfect-matching
  case never occurs for a = b. Every |X| = n+1 family with a+b even is now proved (O1 + Q♯).

**Computed** (`t2_qsharp.py`, `run_t2.sh`, `logs/t2_*.json`, `logs/t2_summary.txt`). For every non-PM
family:
- (a) every non-cut vertex of a component with ≥ 3 vertices satisfies Q♯(x);
- (b) at a random such x, the proof's special point has Gv = 0 and q̃ is reached exactly; M[I_x] is
  diagonal with nonzero diagonal; arcs with x ∉ W are 0;
- (c) at a generic point of the x-pivot family, det M ≠ 0 and det M = Π_{i∉I_x} M_ii · det M[I_x];
- (d) on a sample, M was built literally from (φ, F).

| set | families (non-PM) | odd / even | (a) fail | (b) fail | (c) fail | literal (d) |
|---|---|---|---|---|---|---|
| D np1 | 43 179 | 29 862 / 13 317 | 0 | 0 | 0 | 240, 0 mismatches |
| F U = X cores (np1pm_full) | 10 804 | 7 730 / 3 074 | 0 | 0 | 0 | 240, 0 |
| G adversarial odd | 12 480 | 12 480 / 0 | 0 | 0 | 0 | 240, 0 |
| G adversarial even + even2 | 6 835 | 0 / 6 835 | 0 | 0 | 0 | 480, 0 |
| my exhaustive (3,4,6), (3,5,7) | 8 + 2 910 (complete) | | 0 | 0 | 0 | sampled |
| my enumeration (4,4,7), first 887 578 families | 103 714 with U = X | all odd | 0 | 0 | 0 | sampled |

- *Control.* For the generic point, M[I_x] has nonzero off-diagonal entries in 24 556 of the tested
  cases. So the specialisation is doing real work, and the test would see a failure.
- The (3,4,6) and (3,5,7) family counts, 682 and 51 068, equal round 2's independent enumeration
  exactly.

## 2. Theorem C — VERIFIED

**Hand check.**
- A generic combination of a cycle basis is nonzero on every non-bridge edge. Each edge on a cycle lies
  in some fundamental cycle, so (i) gives h_T ≠ 0.
- Vertex sums are 0, so (Gv)_u = v_u⁻¹ Σ_{e∋u} h_e = 0.
- G is supported on 𝒯 ∪ E, and labels are never T-pairs. So nonzero off-diagonal entries lie on
  E-labelled arcs, and (ii) gives a topological order in which M is triangular.
- The diagonal is g_{T_i} v(r_i) ≠ 0. Then Lemma 1 applies.

**The remarks.**
- The converse remark is correct: with full-support v, Gv = 0 ⇔ h has vertex sums 0 ⇔ h lies in the
  cycle space. The incidence kernel over K is the GF(2) cycle space tensored up.
- The dual form is the bridge criterion and is correct.
- The strong-component remark is standard. Its "pair pivot" consequence was not re-checked, because
  it is not used anywhere.

**Containment of E-PM.**
- E-PM's hypothesis is: 𝒯 a perfect matching, μ a disjoint perfect matching, and acyclic μ-labelled
  arcs (CALBET_E §4).
- With E = μ, 𝒯 ∪ μ is a union of even cycles, so (i) holds, and (ii) is the hypothesis.
- E-PM is therefore literally a special case. Theorem C is strictly more general: 𝒯 arbitrary, E
  arbitrary. Theorem C's balanced h is exactly E's balancing condition.

**Computed** (`t3_pm_C.py`, `logs/t3_summary.txt`).
- *PM families.* E = a good disjoint μ found by my own backtracking. M is triangular in the topological
  order, with nonzero diagonal and det ≠ 0. A literal M was used on a sample.
- *Non-PM families* (generality test). E = free pairs plus labels added greedily while the E-arcs stay
  acyclic. When (i) held, the certificate was checked.

| set | PM families | with good disjoint μ | C fail | non-PM with (i)+(ii) | C fail |
|---|---|---|---|---|---|
| D pm | 21 028 | 21 027 (the 1 without is E's exception, which has a free pair) | 0 | — | — |
| N1 counterexamples + E's exception | 5 | 4 | 0 | — | — |
| G adv_pm_only | 13 304 | 13 304 | 0 | — | — |
| G sat (saturated PM) | 8 018 | 8 018 | 0 | — | — |
| F U = X cores | 3 650 | 3 650 | 0 | 10 748 / 10 804 | 0 |
| D np1 sample | — | — | — | 2 082 / 2 100 | 0 |

## 3. Perfect-matching partial result (Q♯⁺) — VERIFIED

**Hand check.**
- Replacing 𝒯_K by H_K = 𝒯_K ∪ Free_K keeps Lemma 2: every label inside K is neither a T-pair nor free.
  It also keeps the first factor, because T_i ∈ H_K.
- Lemma 3 then applies to H_K.
- For a perfect matching, Z_x = ∅ (x is a leaf, §1.3), and the only T-neighbour x′ is isolated in 𝒯_K.
  So Q♯⁺(x) ⇔ x′ has a free pair {x′, s} with s ≠ x.
- A free pair {u, w} gives x′ = u and x = partner(u). Here w ≠ x because {u, x} ∈ 𝒯 and {u, w} is non-T,
  so both points lie in K.
- H_K is the largest admissible support: any label inside K must be excluded.

**Computed.**
- The "iff" was checked for every x of every PM family: **0 failures** over D pm, adv_pm_only, sat,
  F cores, the N1 counterexamples and E's exception.
- On every PM family with a free pair, the special point gives a diagonal M[I_x] with nonzero diagonal,
  and a generic Q♯⁺ point gives det ≠ 0.
- Coverage: D pm 17 647, F cores 456, adv 8 670, the N1 counterexamples 1, E's exception 1. **0
  failures.**
- Exhaustive PM runs: (3,4,6) is complete (136 U = X PM families); (3,6,8) and (4,5,8) are partial,
  with 49 063 and 18 397 U = X PM families. **Every one has a free pair.** I found no saturated family
  with a ≤ 3, and at a = 3 none can exist at these sizes.
- G's counts are reproduced exactly:
  - saturated: 3 381 + 3 (cex) = 3 384;
  - free: 17 647 + 1 + 1 = 17 649;
  - F's PM cores: 3 194 + 3 = 3 197 saturated;
  - adversarial: 8 670 / 4 634.
- E's exception is not saturated, and Q♯⁺ certifies it.

**Adversarial search against Conjecture S** (`t6_satsearch.py`). Random greedy maximal families with all
T-pairs in a fixed perfect matching, plus drop-and-regrow toward saturation:

| type | runs | saturated found | good disjoint μ | none | Lemma N generic zero |
|---|---|---|---|---|---|
| (4,5), N = 8 | 5 031 | 189 (m = 10–15) | 189 | 0 | 0 |
| (4,7), N = 10 | 251 | 11 (m = 21–23) | 11 | 0 | 0 |
| (5,6), N = 10 (two seeds) | 64 | 31 (m = 36–45) | 31 | 0 | 0 |
| (3,6), (3,8) | 46 681 | 0 (min free pairs 12, 24) | — | — | — |

A (6,7) run was stopped by me: a single greedy pass over 7 560 items exceeded the time budget, and it gave no output. So Conjecture S survives this search, but it remains unproved (§5).

## 4. External Theorem P6 — VERIFIED

**Hand check of the note's proof.**
- *The class I_P.* S_i∩P = C_j∩P = ∅, so A_i∩B_j = P ∪ (S_i∩C_j). Validity forces S_i∩C_j ≠ ∅, while
  S_i∩C_i = ∅. So (S_i, C_i) is a uniform Bollobás system of type (a−2, b−2), and |I_P| ≤ C(n−2, a−2).
  For a = 2 this is ≤ 1.
- *The class I_pq.* p ∈ S_j ⇒ p ∉ B_j, and q ∈ C_i ⇒ q ∉ A_i. So intersections are unchanged.
  p, q ∉ T_i, so T_i is unchanged and the type is (a−1, b−1). The class's down-set is inside ↓𝒯, so it
  is valid.
- *The third class* is symmetric. The three classes are disjoint and cover I by hypothesis.
- *Identity.* In f(a,b) = Σ_{c=2}^{a} 2^{c−2} C(a+b−2c, a−c), the c = 2 term is C(n−2, a−2). Shifting
  c = c′+1 in the rest gives exactly 2f(a−1, b−1); the types (a−1, b−1) keep a−1 ≤ b−1.
- *Lemma P1 (i)–(ii)* agree with round 2.
- *Corollary P7* is correct: m(4,5) = f(4,5) = 20 by Theorem 4, and (b) holds for b ≥ 5.
- Two small points that are already implicit in the note:
  - the hypothesis forces P ⊆ Y_i for every i;
  - for a = 3 the deleted classes have type (2, b−1), with bound 1 = f(2, ·).

**Computed** (`t4_p6.py`, `logs/t4_p6.json`, `logs/t4_p6b.json`).
- The identity, P1(i) and P1(ii) hold for 3 ≤ a ≤ b ≤ 60: 1 711 cases, 0 failures.
- On every stored family with a split T-pair, I checked:
  - I_P is Bollobás, with A_i∩B_j = P ∪ (S_i∩C_j) and |I_P| ≤ C(n−2, a−2);
  - both deleted classes have type (a−1, b−1), unchanged T and unchanged intersections;
  - both deleted classes are literally valid and of size ≤ f(a−1, b−1).

  Result: **0 failures**. Split counts: np1 328 / 43 180; pm 5 555 / 21 028; F's U = X cores, non-PM
  1 / 10 804, PM 0 / 3 650; H's excess cores 2 / 171; E's exception 1. These match G's and H's counts.
  G's "3 / 10 829" includes 25 small/hard cores that I did not load.
- Exhaustive (3,4,6) and (3,5,7), and (4,4,7) partial: **0 failures** in 379, 7 312 and 365 137
  split-pair families respectively.
- *Random families forced into split position* (P = {0,1}, 300 + 300 families, (3,4)–(5,6), N = n+1 and
  n+2): 0 failures of the proof steps.
  - The flagged "fails" in the first run were families in which no item had T_i = P. Then P is not a
    T-pair and the theorem does not apply; the second run separates this case. P6's proof does not in
    fact need I_P ≠ ∅.
  - Maximum m/f = 1.0.
- *Control.* Without the hypothesis (an item with p ∈ S_i but q ∉ C_i), the deleted class breaks
  (wrong type or invalid) in 157 / 199 and 157 / 200 cases (two seeds). The hypothesis is needed.

## 5. The logical chain — GAP (two holes)

### 5.1 What is proved

Each proved piece, its status, and where it was checked:

1. **Bound-level induction on a+b.**
   - Base cases: a = 2 (m ≤ 1), a = 3 (Bollobás), a = 4 (Theorem 4), and restricted |X| = n
     (Theorem R).
   - Reductions: merge, splitter, SD, XS (F; round 2 verified with fixes), P6 (§4), MD_k (§6).
   - Consequence: **the conjecture follows from m ≤ f for cores** — valid, a ≥ 5, not restricted / O1 /
     U, merge-free, and with no splitter, SD or XS.
2. **|X| = n+1, U ≠ X**: Corollary O1 (round 1).
3. **|X| = n+1, U = X, 𝒯 not a perfect matching**: Theorem Q♯ (§1). This proves the conjecture for every
   family with |X| = n+1 and a+b even, and in particular every a = b.
4. **|X| = n+1, U = X, 𝒯 a perfect matching, some non-T pair labels no arc**: Q♯⁺ (§3).
5. **|X| ≥ n+2** (excess cores). Proved *sufficient conditions* only: H1, O / O′ (round 1), P6, MD_k.
   None of these is shown to cover every excess core.

Q♯, Q♯⁺ and C prove Lemma N (det M ≢ 0) for their families, so they give m ≤ g(n, a−2) = f(a,b). This
uses (I2), so b ≥ a after transposing. They need no induction hypothesis.

### 5.2 The remaining holes (exactly these)

- **Hole 1 — saturated perfect-matching cores.**
  - The class: a ≥ 5, b ≥ a+1 with a+b odd, |X| = a+b−1 even, U = X, 𝒯 a perfect matching of X, and
    every non-T pair equal to A_i∩B_j for some i ≠ j. Needed: m ≤ f(a,b).
  - Conjecture S (a good disjoint μ, or any Theorem C set E) would close it. It is verified on every
    saturated family available. That is 3 384 in D's sets and the N1 counterexamples, 4 634 adversarial,
    and 8 018 in `g/data/sat.jsonl` (overlaps not removed), plus 231 found by my search. It is
    **unproved**.
  - The smallest open type is (5,6), |X| = 10.
  - a = 4 saturated families are leaves via Theorem 4.
- **Hole 2 — cores with |X| ≥ n+2.**
  - No general argument exists. H's own note says so (CALBET_H §6, "OPEN 1").
  - Its three survivors refute the sharp form "MD_2/P6-irreducible ⇒ O′-certified". These are (5,5),
    e = 2, |U| = n = 8, 𝒯 a perfect matching of U, two outside points, and a 2-cycle in D_U.
  - They are certified only by a computed Proposition E certificate.

### 5.3 The coordinator's reading of the |X| ≥ n+2 case

The proposed reading, "H1 + MD_k + O′ + P6, with a perfect-matching subcase open", **overstates what is
proved.**
- H1, MD_k, O′ and P6 are each sufficient conditions.
- No theorem says every excess core satisfies one of them unless it lies in a "perfect-matching
  subcase".
- The survivors are the only families found that escape all four. Their shape (𝒯 a perfect matching of
  U, |U| = n, e = 2) is an empirical observation on 74 generated cores. It is not a proved reduction.
- **Correct wording:** "|X| ≥ n+2: OPEN. Proved sufficient conditions are H1, O/O′, P6 and MD_k. On all
  245 tested excess cores, all but 3 close by them, and those 3 have 𝒯 a perfect matching of an n-set
  U."

### 5.4 Smaller remarks on the chain

- Q♯ / Q♯⁺ / C are not core-specific. They can be added as leaves of the reducer, so the |X| = n+1 part
  of the chain needs no reduction at all outside Hole 1.
- The non-refereed inputs to the chain are now:
  - the classical equality case of Bollobás's theorem (Theorem 4), refereed in round 1 as a citation;
  - nothing else.
- CALBET_E's Theorem A gap from round 2 is not on the chain.

## 6. Agent H — Theorem H1, Lemma MD_k, Lemma M

### 6.1 Theorem H1 — VERIFIED

**Hand check.**
- An arc of D_K carries y ∈ (A_i∩B_j) \ K. Since y ∉ K ⊇ U, y ∈ S_i and y ∈ C_j.
- Around a cycle, consecutive carried points satisfy y_t ∈ C_{i_{t+1}}\K and y_{t+1} ∈ S_{i_{t+1}}\K,
  so y_t < y_{t+1}. This is a contradiction, so D_K is acyclic, and Theorem O (round 1) applies.
- For e = 1 there is one outside point. It is never on both sides of an item, so the order condition
  is vacuous. This is O1.

**Computed** (`t7_h.py`). Over 141 families (H's 171 stored, 74 generated and 3 survivors, plus 150
random families with e = 1–3 and |U| ≤ n), and every n-set K ⊇ U:
- the order condition held for 84 (family, K) pairs, in 70 families;
- D_K was acyclic in every one of them: **0 failures**;
- for e = 1, the order condition held for every K: 0 failures (38 cases).

### 6.2 Lemma MD_k and the Pascal inequality — VERIFIED

**Pascal inequality.**
- The edge cases a = 2 or b = 2, with φ = 0 below 2, are right.
- 3 ≤ a < b is an identity, and a = b is strict by 2^{a−2}.
- The iteration regroups C(k,p) = C(k−1,p) + C(k−1,p−1) and uses φ(a′, b′+1) ≥ φ(a′−1, b′+1) + φ(a′, b′).
  The induction is fine, including when entries drop below 2.

**MD_k.**
- D_i ⊆ S_i and E_i ⊆ C_i keep the diagonal T_i.
- Non-empty parts have both entries ≥ 2.
- Each part is bounded by the induction hypothesis at a+b−k (after transposing if needed). Only
  per-part validity is used, and that is exactly what is assumed.

**Computed.** The inequality and the MD_k sum bound hold for 2 ≤ a, b ≤ 30 and k ≤ 8: 0 / 0 failures.

### 6.3 Lemma M — VERIFIED WITH FIXES (wording)

Each core condition passes to a valid superfamily F ⊇ C on the same ground set:
- *Restricted, O1, U:* U_C ⊆ U_F.
- *Merge-free:* non-U_F points are non-U_C, and they already co-occur in C.
- *Splitter:* a splitter of F is a splitter of C.
- *SD / MD_k / XS:* restrict the decomposition to C. A subfamily of a valid part is valid, and an
  admissibility check against ↓𝒯_F is stronger than one against ↓𝒯_C.
- *P6:* restriction also works. It needs only the split condition on items, not I_P ≠ ∅.

**Fixes.**
- (1) The statement must keep "merge-free core" and "same ground set X_C = X_F", as the proof does. The
  Outcome line "every valid superfamily of a merge-free core" is fine. Any shorter paraphrase such as
  "any valid superfamily of a core is a core" (the coordinator's wording) is wrong without these two
  conditions: new points can break merge-freeness.
- (2) Lemma M covers F's core notion, which is closed under SD, XS, split and merge, and also MD_k / P6
  irreducibility. It does **not** say that O′-failure is inherited, and H does not claim this.

**Computed.** All 245 stored and generated excess cores start as cores under the exactly testable
conditions (non-restricted, not O1, not U, merge-free, splitter-free). Grown on their own ground sets
(158 grown, 382 items added in total), the superfamilies stay valid and keep every one of those
conditions: **0 violations**.
- Largest m reached: 42 at (5,5), e = 2; 14 at (5,5), e = 3; 68 at (5,6), e = 2. These match H's figures.
- The SD and XS parts of the lemma are checked by hand only.

**Survivors** (§5.2). All three are valid, of type (5,5) with m = 38, 36, 36 (none over f = 48), e = 2, |U| = n = 8, and 𝒯 a perfect matching of U. D_U is cyclic and contains a 2-cycle in each. H's description is confirmed.

## Computation summary (`compute/calbet/referee3/`)

| file | content |
|---|---|
| `r3lib.py` | GF(2^16), det / rank / inverse / nullspace, families, literal validity, literal (G3) meet matrix, (G,v) → (φ,F), loaders |
| `t0_selftest.py` | field axioms, det multiplicativity, rank / nullspace / inverse consistency |
| `qs.py` | own Q♯ / Q♯⁺ special and generic points, Theorem C point, good-μ search |
| `famtests.py` | per-family battery (Lemma N generic, Q♯, Q♯⁺, Theorem C, P6 classes) |
| `fenum.py` | exhaustive enumerator (incremental literal validity) |
| `t1_lemma1.py` | item 1, Lemma 1 |
| `t2_qsharp.py`, `run_t2.sh` | item 1 on all stored sets |
| `t3_pm_C.py`, `run_t3.sh` | items 2, 3 |
| `t4_p6.py` | item 4 |
| `t5_exh.py` | exhaustive (3,4,6), (3,5,7) complete; (4,4,7), (3,6,8), (4,5,8) partial |
| `t6_satsearch.py` | adversarial search against Conjecture S |
| `t7_h.py`, `run_t7.sh` | item 6 |

Exhaustive totals: (3,4,6) 682 families, (3,5,7) 51 068, (4,4,7) 887 578 (150 s cap), (3,4,6)-PM 928,
(3,6,8)-PM 516 864 (cap), (4,5,8)-PM 3 008 908 (cap). Over f: **0**. Battery failures: **0**.
