# Referee report, round 5: Calbet two-families conjecture (CALBET_K, CALBET_L)

Independent adversarial pass on agent K's Hole-1 lemmas and agent L's Hole-2 lemmas (rounds 1–3 of
CALBET_L, including §8 added during this round). Every proof was re-derived by hand from the notes
before any code was run. Checkers are in `compute/calbet/referee5/`. They are new code. The only code
reused is the referee-4 library `compute/calbet/referee4/r4lib.py` (GF(2^16), modulus
x^16+x^5+x^3+x^2+1; det, rank, literal validity, literal (G3) meet matrix, data loaders), plus a
cross-check against referee-4's `itools.M0`. No agent code is imported. Agents' files are read as data
only. Logs are in `compute/calbet/referee5/logs/` and use relative names.

## Verdicts

| # | item | verdict |
|---|---|---|
| K-a | Lemma K1 (m − t_P ≤ f) | **VERIFIED** |
| K-b | Theorem-D vertex-cover cuts | **VERIFIED** |
| K-c | Schur / Cauchy–Binet form of det M₀(x) | **VERIFIED** |
| K-d | Lemma K3 | **VERIFIED WITH FIXES** (one wording fix) |
| K-e | Lemma K1′ and the computed Conjecture K at (5,6) it rests on | **VERIFIED** (own exact search, two solvers, all 280 p, no orbit reduction) |
| K-f | Refutation of Conjecture K at (5,8), (6,7) | **VERIFIED** (re-derived three independent ways) |
| L-0 | Lemma L0 | **VERIFIED** |
| L-1 | Lemma L1 | **VERIFIED** |
| L-2 | Theorem L2 | **VERIFIED** |
| L-3 | Proposition L3 / Theorem L3 | **VERIFIED WITH FIXES** (F's support in "N(𝓕_P)") |
| L-4 | Lemma L4 (T-merge), det level and bound level | **VERIFIED** |
| L-6 | Theorem L6 (P6-det at e = 2, both-null) | **VERIFIED** |
| L-7 | Lemma L7 (o-separation) | **FALSE as stated; true with U = X (fix given)**. Explicit counterexample, §2.7 |
| L-8 | Lemma L8 (soft merge = shift) | **VERIFIED** |
| L-9 | Lemma L9 (push-out), det level and bound level | **VERIFIED** |
| L-81 | §8.1 shift characterisation | **VERIFIED WITH FIXES** (single shift correct; the push-out sentence is wrong for y ∈ T) |
| L-11 | Lemma L11 (one-sided push-out, free completion) | **VERIFIED** (A-side rank bound and re-chosen B-sides both correct; B-side version needs (ι_F)ᵀ) |
| L-10 | Theorem L10 | **GAP for U ≠ X** (same missing case as L7), VERIFIED for U = X; no counterexample found (§2.12) |
| C-1 | 72/245 by T-merge chain + O1/Q♯ | **VERIFIED** (exact recount: 72, same split) |
| C-2 | 102/245 by push-out chain + O1/Q♯ | **VERIFIED WITH FIXES**: my count is **103**. Generated run 2 #26 also closes (one push-out → O1) |
| C-3 | 141/142 and 243/245 via L11 + O1/Q♯ | **VERIFIED WITH FIXES**: my count is 142/142 and **245/245**. The closures are unconditional, but at bound level they carry no information (§2.11); they are meaningful at c-vector level, which every chain found here attains |

Nothing in Hole 1 or Hole 2 is closed by this round. The one FALSE item (L7) is not used by any
coverage claim.

---

## 1. CALBET_K

Setting (K §0): |X| = n+1, 𝒯 = PM {2k, 2k+1}, strong model (A∩B ∈ 𝒯, |A_i∩B_j| ≥ 2 and
A_i∩B_j ∉ 𝒯 for i ≠ j). I wrote my own strong-valid generator (`r5lib.greedy_pm`) at (4,5), (5,6),
(4,7), (5,8), (6,7). It has four modes: uniform saturated; Π_{P0} first; α/β of P0 first (large M₀);
and truncated. I also wrote my own M₀(x), h_ε, H(h), and (G, v) → (φ, F) construction.
`t1_K.py` covered 11 026 + 462 families in total (`logs/t1_K_s2.out`, plus a 40 s smoke run).

### 1.1 Lemma K1 — VERIFIED
*Statement.* For every strong-valid PM family and every T-pair P: m − t_P ≤ f.

*Hand check.*
- h = Σ_{Q≠P} β_Q(1_Q + 1_{x′q} + 1_{x′q̄}) is a sum of triangles, so h ∈ 𝒵.
- h(Q) = β_Q, because the only other contributions are to pairs {x′, ·}.
- On F′ = {T_i ≠ P}, the nonzero labels are non-T pairs in supp h, i.e. {x′, u}. An arc i → j needs
  x′ ∈ A_i ∩ B_j.
- A path i → j → k puts x′ ∈ B_j ∩ A_j = T_j, so T_j = P, which is excluded.
- A digraph with no 2-path has no cycle, so it is acyclic. H is triangular with diagonal β_{T_i} ≠ 0.
- Lemma V with full-support v (refereed, round 4) gives det M(F′) ≠ 0, and Theorem R gives |F′| ≤ f.
- Every subfamily of a strong-valid family is strong-valid, and no singleton labels occur. Correct.

*Computed.* 114 810 (family, P, apex x′) cases, from `logs/t1_K_s2.out`.
- h ∈ 𝒵: always.
- Arc digraph acyclic: always.
- det H ≠ 0: always.
- Literal (G3) det M(F′) ≠ 0 at the (φ, F) built from (h, random v), on a 15 % sample with |F′| ≤ 60:
  0 zeros.

### 1.2 Theorem-D vertex-cover cuts — VERIFIED
*Statement.* For (x, w0), let R meet every a-arc of D₀(x, w0). Then |F − R| ≤ f, so m ≤ f + τ, where τ
is the minimum vertex cover of the a-arc graph.

*Hand check.*
- a-arcs labelled {x, w0} go from x ∈ A (Π ∪ α) with w0 ∈ A, to x ∈ B (Π ∪ β) with w0 ∈ B.
- Ta = α_{w0∈A} ∪ Π_{w0∈S} and Hd = β_{w0∈B} ∪ Π_{w0∈C} are disjoint, so the a-arc graph is bipartite
  and one-directional.
- After deleting R, only b-arcs Π → α and β → Π remain, and these are acyclic.
- Theorem D (refereed) applies to F − R, which is strong-valid.
- The minimum R is a König cover, i.e. a min s–t cut. Correct.

*Computed.* 42 776 random (family, x, w0) cases, using a König cover from my own matching code.
- Tails ∩ heads = ∅: 42 776 / 42 776.
- D₀ of F − R acyclic: always.
- det M₀(x, w0) ≠ 0: always.
- On 8 849 of them, the own H(h_ε) polynomial (exact interpolation) has lowest order exactly |Π|.

### 1.3 Schur / Cauchy–Binet form — VERIFIED
*Statement.* det M₀ = Π_{α∪β} β_T · det S, with S = [I | X̃_α] Y [I ; X̃_β] = σI + X̃_αY_αΠ + Y_ΠβX̃_β + X̃_αY_αβX̃_β.

*Hand check.*
- Order the blocks as (Π, α, β). The (α ∪ β) block [[D_α, Y_αβ], [0, D_β]] is upper triangular, since
  β → α is dropped.
- Its inverse is [[D_α⁻¹, D_α⁻¹Y_αβD_β⁻¹], [0, D_β⁻¹]] (char 2).
- The Schur complement expands to exactly the four terms.
- σ = Σ_{u∈K} a′_u (CALBET_I §3), so S = Σ_u a′_u (I + L_u).

*Computed.*
- Own Schur product against own det M₀: 42 776 / 42 776 equal.
- Own M₀ against referee-4 `itools.M0`: 3 966 / 3 966 equal.

### 1.4 Lemma K3 — VERIFIED WITH FIXES
*Statement.* If Π_P = {p} and no α → β arc is labelled {x, r_p}, then D′(x) holds.

*Hand check.*
- p → α_j → p has x-label v ∈ A_j ∩ B_p ∖ P ⊆ C_p.
- p → β_l → p has x-label in A_p ∖ P = S_p.
- Only α → β excursions can carry the label r_p.
- S is linear in a′ (every excursion has exactly one x-arc), and σ contains a′_{r_p}. So the
  a′_{r_p}-coefficient of S is 1 under the hypothesis, and S ≢ 0. Correct.

*Fix (wording).* The note's "equivalently: D₀(x, r_p) has no a-arcs into or out of p" is vacuous. That
condition always holds, since r_p ∉ A_p ∪ B_p. The equivalent condition is "D₀(x, r_p) has **no
a-arcs at all**". In that form K3 is the special case w0 = r_p of Theorem D, because the b-arcs alone
are acyclic.

*Computed.*
- 80 302 configurations {p} ∪ α ∪ β satisfying the hypothesis. In each, the coefficient c_{r_p}
  (S at a′ = e_{r_p}, divided by Π β_T) equals exactly 1, and det M₀ ≠ 0.
- The other 36 597 configurations were also nonzero.

### 1.5 Lemma K1′ and the computed Conjecture K at (5,6) — VERIFIED
*Logic.*
- Keep one p ∈ Π_P. F′ is strong-valid with |Π_P| = 1.
- o-items do not enter M₀ (Lemma D1).
- So Conjecture K at (5,6) gives some x ∈ P with det M₀ ≢ 0.
- Theorem D′ gives m − t_P + 1 ≤ 75. Correct, given Conjecture K at (5,6).

*The computed input, re-derived.*
- I re-derived the exact criterion by hand. With Π = {p}, S^x = Σ_w a′_w(1 + Σ_e μ_e), and Laurent
  monomials are linearly independent.
- So "det M₀(x) ≡ 0" is equivalent to: for all (w, μ), #{excursions with label w and monomial μ} ≡ [μ = 1]
  (mod 2).
- I encoded it myself (`t2_conjK.py`): monomial reduction, AND-variables for α → β excursions, and
  Tseitin XOR chains.
- **Encoding validated both ways.** On 654 276 random sub-configurations the parity prediction agreed
  with numeric det M₀ (4 draws) every time. All 24 "only x fails" (4,5) solutions found by the solver
  were confirmed numerically.
- **Search over every p with T_p = P = {0,1}** (no orbit reduction; `logs/t2_search_*.jsonl`), both
  orientations required to fail:

| (a,b) | p | CaDiCaL (pysat) | CP-SAT |
|---|---|---|---|
| (4,5) | 60 | 60 INFEASIBLE | — |
| (4,7) | 168 | 168 INFEASIBLE | — |
| (5,6) | 280 | **280 INFEASIBLE** | **280 INFEASIBLE** |
| (5,8) | 840 | 600 INFEASIBLE, **240 FEASIBLE** (each re-checked: strong-valid, det M₀ ≡ 0 at both orientations, 6 draws) | — |

So Conjecture K holds at (4,5), (4,7) and (5,6), and Lemma K1′ (m ≤ 74 + t_P at (5,6)) is proved.

### 1.6 Refutation of Conjecture K at (5,8), (6,7) — VERIFIED
I took the 10 FEASIBLE configurations stored in `k/logs/conjK_{5_8,6_7}_{cpsat,sat}_gen.json` (2 at
(5,8), 8 at (6,7), 4 orbits at (6,7)). For every one (`logs/t2_refute.out`):
- it is strong-valid, with |Π_P| = 1 and no o-items;
- own det M₀(x) = det M₀(x′) = 0 at 8 random points each;
- the own H(h_ε) ε-polynomial has lowest order 2 > |Π| = 1 at both orientations;
- **the literal (G3) det M at the (φ, F) built from h_ε (no Lemma V) also has lowest order 2**;
- my parity system is satisfied;
- generic det M ≠ 0, so the bound itself is not at stake.

My own (5,8) search (§1.5) independently finds 240 failing p.

The extended Hole-1 families `K_5_8_ext0/1` (m = 117, 114) are literally valid, have every T present,
are maximal and have no free pair. D′ fails at exactly orientations 0 and 1 and holds at the other 10
(`logs/t2b_ext.out`).

*Remark.* The round-3 m = 79 family has no free pair ("saturated" in CALBET_G's sense), but it is
**not maximal**: items can still be added.

---

## 2. CALBET_L

My own generator `r5lib.gen_family` builds families with prescribed T-graphs of four kinds:
perfect matching, matching plus extra edges, random edge cover, and partial (U ≠ X). Families are
greedy, either truncated or near-maximal, with e = 2, 3. Validity is always re-checked by referee-4's
literal test. Tests are in `t3_L.py`; all counts below are 0 failures unless stated.

### 2.0 Lemma L0 — VERIFIED
*Hand check.*
- F has no pair at u, so G(u, ·) = 0. Every term with u ∈ W has Q ∋ u, so N[𝒜, ℬ] = 0.
- |𝒜| + |ℬ| = m − r_u + t_u. Frobenius–König then gives the zero determinant.

*Computed.*
- 7 111 isolated-point cases: the zero block always vanishes.
- 2 831 cases with t_u > r_u: det N_K = 0 in all of them.

### 2.1 Lemma L1 — VERIFIED
*Hand check.* Steps 1–5 are correct:
- W ⊆ K kills every term, by validity and because w ∉ U has no T-pair.
- Cycle vertices lie in J_K.
- For i ∉ J, T_i ⊆ K and N_ii = g_T π(R_i).

*Computed.* 6 556 (family, random K).
- All 226 736 off-diagonal entries with W ⊆ K are 0.
- N_ii = g_T π(R_i) entrywise.
- det N_K equals the product formula exactly.

### 2.2 Theorem L2 — VERIFIED
*Hand check.*
- q_z = G_K p_z vanishes on κ_z, so killed entries G(z, u)π(R) vanish.
- The rest is acyclic, so the block is triangular, and the SCC factorisation is a polynomial identity.
- The remarks (e = 1 gives Q♯; {x, y}-arcs are acyclic) are correct.

*Computed.* 57 245 special points (seeds 1 and 22), with κ a random pivot block plus random extra labels.
- Killed entries are literally 0.
- There are no entries off the combinatorial support.
- In 16 515 cases with all diagonals nonzero, det N_K[C] equals the diagonal product and is ≠ 0.

### 2.3 Proposition L3 / Theorem L3 — VERIFIED WITH FIXES
*Hand check.*
- J = Π ∪ α ∪ β, because 𝒯 is a matching.
- The arc directions and closed forms are J1 with π(P) = 1, π({x,s}) = p_y(s), π({y,s}) = p_x(s),
  π(R) = Λ(R).
- In Theorem L3: p_z = 0 on Z̄_z kills q_z on Z_z. The z′-arcs are acyclic (α < Π < β, or the
  reverse). Each Λ(R_i) keeps a free p_z-coordinate, and γ ≢ 0.
- o-item factors that vanish at the special point are harmless: they are separate polynomial factors
  in L1.

*Computed.*
- 309 PM e = 2 families: 241 290 J-entries equal the closed forms, and all directions are as listed.
- 1 261 Theorem-L3 hypotheses: the J-block is literally triangular with det ≠ 0.

*Fix.* In "det N_{X∖P}(𝓕_P)", F must be supported on 𝒯_K **of 𝓕**, not of 𝓕_P. 𝓕_P may miss some
T-pairs.

### 2.4 Lemma L4 (T-merge) — VERIFIED
*Hand check, line by line.*
1. (i) gives injectivity on each Y_i.
2. In the cross case (y ∈ A_i, y′ ∈ B_j), W′ = W ∪ {y}. W′ ⊆ T′_k would force W ∈ {∅, {t}} with t ∈ T_k,
   which is invalid in 𝓕.
3. In the non-cross case the only new inclusions are W ∈ {{y}, {y,t}} with T_k = {y′, t}, or the
   symmetric case. These are exactly the exclusions in (ii).
4. Coincident items would give W′_ij = T′_j.
5. Det level: ψ is injective on each A_i and each B_j, and repeated columns vanish on both sides.

*Computed.*
- 2 406 merges satisfying (i)–(ii), 635 of them with y, y′ ∈ U: all literally valid, distinct, same type.
- On 708 of them, M(𝓕)(φ′ψ, F) = M(𝓕′)(φ′, F) entrywise.
- *Control:* in all 273 cases where (i) holds but (ii) fails, the merged list is invalid or has
  duplicates. So (ii) is not slack.

### 2.6 Theorem L6 — VERIFIED
*Hand check.*
- G₀(x, ·) = G₀(y, ·) = 0. Π rows and columns cost ≥ 1 (a_i ∩ b_j ≠ ∅ whenever Π is involved).
- The order-0 entries are α→α, β→β and the α/β diagonals.
- Equality forces Π to be fixed (there is no Π→Π arc).
- α×α at order 0 is J1 of α′ with (G₀, Λ). Here R ⊆ K because x ∈ A_i∖Q and y ∈ B_j.
- The parameter variety {(p_x, p_y, F₀) : F₀p_x = F₀p_y = 0} is irreducible, so the product of the
  nonzero factors is nonzero.
- α′ and β′ are valid of type (a−1, b−1).

*Computed.* 81 693 P6-shaped e = 2 families (seeds 1 and 21) (all of Π/α/β type, random T-graphs), with F₀ = QᵀAQ
(radical ⊇ ⟨p_x, p_y⟩ asserted) and an exact ε-interpolation of the literal (G3) det M.
- Coefficients below |Π| vanish.
- The ε^{|Π|} coefficient **equals** Π F₁(p_x,p_y)Λ(R_i) · det J1(α′) · det J1(β′) in 81 693 / 81 693
  (nonzero in 81 684).

### 2.7 Lemma L7 — FALSE as stated; true with U = X
*The gap.* The proof covers only 2-point K-labels: "an arc touching an o-item with label W ⊆ K has
W ∉ L, W ∉ 𝒯, so F(W) = 0". With U ≠ X there are also singleton labels {w} ⊆ K (w ∉ U). Their terms are
Q = {w, u} with u ∈ A_i. Once F is supported on H = 𝒯_K ∪ L ⊋ 𝒯_K:
- if u ∈ K and {w, u} ∈ L, then F(e_Q) ≠ 0;
- if u ∈ O, then G(u, w) = F(p_u, e_w) = Σ_{Q∈L, Q∋w} g_Q p_u(·) ≠ 0.

L1's step 2 used "w has no F-pair", which fails once L contains a pair at w. So o-items can lie on
support cycles.

*Counterexample* (`t6_L7cex.py`, `logs/t6_L7cex.json`). (a,b) = (4,4), X = {0,…,7} (e = 2):
- A₀ = {1,2,3,7}, B₀ = {0,1,4,7};
- A₁ = {4,5,6,7}, B₁ = {0,3,6,7};
- A₂ = {0,1,2,4}, B₂ = {2,3,4,7};
- A₃ = {0,2,3,7}, B₃ = {1,2,4,7}.

The family is literally valid, with U = {1,2,4,6,7}, P = {2,4}, J = {0,2,3}, o = {1} and L = {{0,7}}.
- The arc 2 → 1 has label {0} ⊆ K (0 ∉ U). Its term Q = {0,2} gives G(2,0) = g_{07}p_2(7) ≠ 0.
- Item 1 also has nonzero out-arcs labelled {4,7}, so it lies on a cycle.
- det N^H_K ≠ Π_o g_Tπ(R) · det N^H_K[J] at **3 / 3** independent points.

The polynomial identity is therefore false.

*Statistics* (`t3_L.py L7`).
- 133 failures in 3 087 U ≠ X cases that have singleton labels touching o-items.
- 0 failures in 5 682 U = X cases.
- 0 failures in 7 143 U ≠ X cases without such labels.

*Fix.* Either assume U = X, which is the setting of the (6,6) PM battery where L7 was used, or remove
from L every pair through a point w such that {w} labels an arc touching an o-item. With the second
fix: 10 732 U ≠ X tests, 0 failures (`t3_L.py L7fix`).

*Impact.* No coverage claim uses L7. §7.3's 12 cases are U = X perfect matchings.

### 2.8 Lemma L8 — VERIFIED
*Hand check.*
- φ(S) is unchanged if y ∉ S.
- φ(S) = φ(sS) + εφ̃(S) if y ∈ S ∌ t.
- φ(S) = εφ̃(S) if y, t ∈ S.
- Bilinearity then lets the row and column powers factor out. No validity is used.

*Computed.* 2 076 cases, including lists already pre-shifted, so invalid lists are covered. Exact
interpolation of degree 2m:
- coefficients below ε^N vanish;
- the ε^N coefficient equals the literal det M(s𝓕) at φ̃(y) = d (nonzero in 994 cases).

### 2.9 Lemma L9 — VERIFIED
*Hand check.*
- This is L8 iterated along the flag.
- After k shifts every remaining y-set contains t₁, …, t_k. No set is all of X, so the process
  terminates.
- Bound level is immediate.

*Computed.* A stronger single-ε form, φ(y) = Σ ε^{k−1}φ(t_k). On 1 041 small families with full
interpolation (degree up to 160):
- coefficients below D = Σ(k_S − 1) vanish;
- the ε^D coefficient equals the literal det M(𝓕*), nonzero in 417 cases.

So det M(𝓕*) ≢ 0 ⇒ det M(𝓕) ≢ 0 is confirmed.

### 2.10 §8.1 shift characterisation — VERIFIED WITH FIXES
*Single shift s_{y→t}.* The case table is correct:
- y ∈ T keeps |T| = 2;
- y ∈ S with t ∈ C, or y ∈ C with t ∈ S, gives |A∩B| = 3, and nothing else does.

The broken item's diagonal is 0, since no Q ⊇ W exists when |W| = 3. Checked on 4 119 424 random
(item, y, t) cases with 0 exceptions.

*Push-out sentence — wrong for y ∈ T.* "An item breaks iff the first target missing from A lies in B,
or the reverse" is false when y ∈ T. Take t_A = first target ∉ A and t_B = first target ∉ B.
- If t_A ≠ t_B, the earlier of the two lies in the other side automatically.
- The item breaks iff **the later one** lies in the other side.
- (A* ∩ B* = (T−y) ∪ {earlier} ∪ ({later} ∩ other side).)

Measured: the note's rule misclassifies 307 365 of 978 197 random y ∈ T cases. The corrected rule
misclassifies 0 of 4 119 424. For y ∈ S or y ∈ C the note's rule is right.

*Impact.* None. The search code checks validity literally.

### 2.11 Lemma L11 — VERIFIED
The coordinator's two questions:
1. **Does the rank bound only need the A-side vectors c_i = ι_Fφ(A_i) to be independent?** Yes.
   - M = (⟨c_i, φ(B_j)⟩), and c_i ∈ Im(ι_F : Λ^a(k^n) → Λ^{a−2}). This image has dimension ≤ f(a,b)
     in characteristic 2 (Lemma R; the same fact was hand-checked in round 4, item J3).
   - So independent c_i give m ≤ f, whatever the B_j are. Validity enters only through the proof of
     independence.
   - The B-sides fix only n = a+b−2, and that is preserved since |B′| = b.
   - Computed: own exterior algebra over GF(2^16) gives rank ι_F = f **exactly** at (3,3), (4,4),
     (4,5), (3,5), (4,6), (5,5) (4, 14, 20, 6, 27, 48), below dim Λ^{a−2} whenever f < it
     (`logs/t5_L11.out`). ⟨c_i, φ(B_j)⟩ equals the literal (G3) entry in 3 269 / 3 269.
2. **May the B-sides be re-chosen?** Yes.
   - Steps 2–4 are correct: c_i(ε) = ε^{k_i−1}(ι_Fφ(A*_i) + O(ε)) by linearity. The note writes
     ε^{k_S}; the exponent is k_S − 1, which is harmless.
   - Independence of the leading vectors lifts to generic ε.
   - det[⟨ι_Fφ(A*_i), φ(B′_j)⟩] ≢ 0 for *any* b-sets B′_j already forces the leading vectors to be
     independent. Validity of 𝓖 is needed only to invoke Lemma N.
   - Computed: in 543 random cases with **arbitrary (non-valid) random B′** and that det ≠ 0, the
     original family's c-vectors at φ_ε are independent. 0 failures.
   - *B-side version:* use v_j = (ι_F)ᵀφ(B_j) ∈ (Λ^a)*, whose span has the same rank ≤ f. 613 cases,
     0 failures.

*Remarks.*
- **Bound-level vacuity.** The bound-level form ("𝓖 valid with m items, so m ≤ f by the conjecture
  for 𝓖") uses neither the push nor 𝓕. Any valid family of size m in a proved class would do.
  Restricted families with m ≤ f always exist. So as a *proof* method it is only meaningful at the
  c-vector level, and a mixed-side chain proves nothing beyond m ≤ f, which is known for every core.
  The note's caveat says this. I agree it must stay attached to every count.
- **Same-side chains.** A same-side chain (all L11 steps on one side, interleaved with L4/L9 steps,
  which transfer either side's c-vectors) does carry c-vector independence back to 𝓕.

### 2.12 Theorem L10 — GAP for U ≠ X, VERIFIED for U = X
*Hand check.*
- Steps 2–3 are L6's argument with F₀ restricted to H. K-labels outside H then have order 1 through F₁.
  Π rows and columns cost ≥ 1. o-items with x ∈ T ≠ P have N_ii(F₀) = 0, so "provided the product is
  nonzero" excludes them correctly.
- Step 1 repeats L7's claim, "an arc touching an o-item has a K-label outside H or a P-label". It
  misses the singleton labels {w} ⊆ K. Their term Q = {w, u} with Q ∈ L has order 0. For U ≠ X an
  o-item can therefore move at order 0, and the formula is not proved.
- With U = X there are no singleton labels and the proof is complete.

*Computed* (`t3_L.py L10`; F₀ generic on H, p_x, p_y in rad F₀, F₁ generic, exact ε-interpolation):
- 3 753 (family, P) cases with the predicted product ≠ 0, out of 172 163 tested with def(H) ≥ 2
  (seeds 11 and 12, 500 s each; `logs/t3_L10_*.out`). The rest have a vanishing product.
- The 3 753 cases are 28 with U = X, 3 327 with U ≠ X and no o-singleton label, and 398 with U ≠ X
  and o-singleton labels.
- In every case the order is |Π| and the lowest coefficient equals the product. **0 failures.**

The gap is narrower than L7's. Because p_x, p_y ∈ rad F₀, the singleton terms with u ∈ P vanish at
order 0 (G₀(z, w) = F₀(p_z, e_w) = 0). This is why L7's counterexample does not transfer. What remains
unproved is an o-item moving at order 0 through singleton arcs whose term Q = {w, u} has u ∈ K and
Q ∈ L. No such case was found. Verdict: **GAP** (the statement is unproved for U ≠ X, not refuted).

*Fix.* Add U = X, or shrink L as in the L7 fix.

**Logged re-runs** (60 s each, new seeds; `logs/t3_*_s31.out`, `logs/t3_*_s32.out`; all 0 failures
except where stated):

| test | volume |
|---|---|
| L0/L1 | 18 796 (family, K); 681 698 W ⊆ K entries; 8 489 cases with t_u > r_u |
| Proposition L3 | 721 141 entries |
| Theorem L3 | 2 778 hypotheses |
| L4 | 7 192 merges; 2 187 det-level checks; control 773 / 773 invalid |
| L8 | 5 186 cases |
| L9 | 2 350 single-ε flag tests |
| §8.1, single shift | 8 363 836 cases |
| §8.1, the note's push rule | wrong in 622 446 / 1 985 551 y ∈ T cases |
| L7 | 173 / 4 084 failures with singleton o-labels; 0 / 17 849 otherwise |
| L7 with the fix | 23 883 tests |


---

## 3. Coverage claims

All recounts use `t4_cover.py`, my own bitmask search. Endpoints are classified on the union of
points X:
- e = 1 and U ≠ X: O1;
- e = 1, U = X and the T-graph not a perfect matching: Q♯;
- e = 1 and a perfect matching: Hole 1;
- e = 0: Theorem R.

Every family on every reported chain is asserted literally valid by referee-4's test, with m distinct
items. The 245 distinct cores are referee-4's dedup of the 248 entries.

### 3.1 T-merge chain: 72/245 — VERIFIED
I ran an exhaustive DFS over all merges satisfying (i)–(ii), down to e ≤ 1 (`logs/t4_tmerge_all.jsonl`).

| set | O1 | Q♯ | Hole 1 | stuck |
|---|---|---|---|---|
| stored (171) | 3 | 6 | 0 | 162 |
| gen1 (44) | 15 | 25 | 0 | 4 |
| gen2 (30) | 7 | 16 | 1 | 6 |

Total closed: **72**, identical to the note, row by row.

*Unconditional.* Yes. L4 is a det-level transfer, and O1 and Q♯ are refereed det-level theorems (rounds 1
and 3).

### 3.2 Push-out chain: 102/245 — VERIFIED WITH FIXES (my count 103)
My search is a pruned DFS over order prefixes for each y. It prunes on the finished items and is
complete for one level. It keeps up to 3 distinct valid 𝓕* per y and then recurses
(`logs/t4_push_all.jsonl`).
- stored: 29 closed (6 O1 + 23 Q♯) and **142 push-out-free**. The 142 agrees with the note, and is
  exhaustive at the first level.
- gen1: 44 / 44 closed.
- gen2: **30 / 30** closed.
- Every T-merge closure is also a push-out closure.

**Correction.** Generated run 2 #26 ((5,6), m = 66, |U| = 10 = n+1, 𝒯 a PM of U) closes in one step.
- Push out y = 6 with order prefix (9, 0, 3).
- 𝓕* is literally valid with 66 distinct items on 10 points, so e = 1.
- |U*| = 9 ≠ |X*|, so O1 applies. Point 10 ∉ U*, and no item has both an in- and an out-arc labelled 10.
- Generic det M ≠ 0 for both 𝓕 and 𝓕* (`t4b_replay.py`, `logs/t4b_replay_g2_26.out`).

The note says every reduction of #26 ends in Hole 1. That is the T-merge result (my DFS also ends in
Hole 1) and it held for their push orders, but not for this order. **The count is 103/245**, and
§8.2's "two left" becomes **one** (stored #75), subject to §3.3.

*Unconditional.* Yes. L9 is a det-level transfer for any order, so these closures prove
det M(𝓕) ≢ 0.

### 3.3 L11 coverage: 141/142 and 243/245
This uses `t4_cover.py l11`. At each level it first tries push-outs (L9). If no push-out closes, it
tries L11 with pushed A-sets (then B-sets) for every y. There are 4 random orders per y, followed by
greedy single-point swaps on the free side. These minimise my own violation count and are capped at
400 iterations. Recursion goes to e ≤ 1. Every family produced is asserted literally valid (referee-4)
with m distinct items (`logs/t4_l11_all.jsonl`).

| set | O1 | Q♯ | not closed |
|---|---|---|---|
| stored, push-out-free (142) | 71 | 71 | **0** |
| all 245 distinct cores | 108 | 137 | **0** |

The chain shapes among the closures are: (L11-A) 139, (push) 102, (push, L11-A) 3, (push, push) 1.
- **Stored #75**, which the note leaves open, closes in one A-side L11 step. y = 1, order
  (2, 9, 8, 10, 7, 1, 6, 4, 5, 3)
  (`t4c_one.py`, `logs/t4c_st75.json`).
- 𝓖 is a literally valid (5,6) family with 19 distinct items on 10 points. Its A-sides are exactly the
  pushed A-sets of #75. U = X and the T-graph is not a matching, so Q♯ applies. Generic det M(𝓖) ≠ 0.
- **Generated run 2 #26** closes already by L9 (§3.2).
- So the correct counts are 142/142 and **245/245**, not 141/142 and 243/245. My search is
  heuristic, so these counts are lower bounds. Each closure is certified by a replayable valid family.

**Unconditional?** Yes. The endpoints are O1 and Q♯ (refereed, det level), and L4, L9 and L11 are
verified above.

**What it means.**
- At bound level an L11 closure is vacuous (§2.11). It shows only that *some* valid family of size m
  lies in a proved class, and m ≤ f is known for every core directly.
- Every chain found here uses at most one L11 step, so it is single-sided. Read at the c-vector level,
  it proves that the core's A-side c-vectors ι_Fφ(A_i) are independent. That is a genuine
  per-family certificate.
- The note should (i) state the counts as c-vector-level certificates, not as "bound-level chains",
  since that is what they attain, and (ii) keep the caveat that saturated families are not reached.
  The note reports 8 of 72 battery families; I did not rerun the battery.
- The note's "two left" (#75, #26) are both closed, so the claim "#26: every reduction found ends in
  Hole 1" must be withdrawn.

---

## 4. Files (`compute/calbet/referee5/`)

| file | content |
|---|---|
| `r5lib.py` | own PM model, strong validity, M₀, h_ε, H(h), (h, v) → (φ, F), general-e generator, N_K point, Plücker minors, ε-interpolation |
| `t1_K.py` | K1, vertex-cover cuts, Schur form, K3; cross-check against referee-4 `M0` |
| `t2_conjK.py` | parity criterion (encode test), exact Conjecture-K search (CaDiCaL / CP-SAT, every p), refutation re-derivation |
| `t2b_ext.py` | the m = 117 / 114 / 79 (5,8) families |
| `t3_L.py` | L0, L1, L2, Prop./Thm L3, L4, L6, L7 (+ fix), L8, L9, L10, §8.1 |
| `t5_L11.py` | rank of ι_F, pairing against (G3), L11 transfer (both sides) |
| `t6_L7cex.py` | the L7 counterexample |
| `t4_cover.py`, `t4b_replay.py` | coverage recounts (T-merge, push-out, L11) and chain replay |
