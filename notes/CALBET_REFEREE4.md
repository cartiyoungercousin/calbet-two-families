# Referee report, round 4: Calbet two-families conjecture (CALBET_J, CALBET_I, the 245 excess cores)

This is an independent adversarial pass. Every proof was re-derived by hand before any code was run.
The checker in `compute/calbet/referee4/` is new code:
- its own GF(2^16) arithmetic, with modulus x^16+x^5+x^3+x^2+1 (different from round 3; primitivity
  is checked at import);
- its own literal validity test (all k) and literal (G3) meet matrix;
- its own (G, v) → (φ, F) construction, generators and exhaustive enumerator;
- its own implementations of J3/J4/J5, h_ε, M_0(x), D_0, swapped star, P6-det, O′, P6 and MD_2
  (CP-SAT), all written from the notes' statements.

It imports no agents' code and no earlier referee code, and reads only data files. Logs are in
`compute/calbet/referee4/logs/` and use relative names only.

## Verdicts

| # | item | verdict |
|---|---|---|
| 1a | Lemma J1 (Plücker-kernel meet formula, excess e) | **VERIFIED** |
| 1b | Theorem J3 (Criterion τ) | **VERIFIED** (counting remark, §1.2) |
| 1c | Theorem J4 (support certificates; one-sided, tri, two-sided) | **VERIFIED**. The hypothesis is a finite combinatorial check, and it does prove H's three survivors |
| 1d | Theorem J5 (e = 2 split-block reduction) | **VERIFIED** |
| 2a | Lemma V (det M = Π v(r_i)/v(T_i) · det H(h)) | **VERIFIED** |
| 2b | Theorem D′ (with Lemmas D1, D2) | **VERIFIED** |
| 2c | Subclasses: Theorem D, (D-wf), (D0), (SS) | **VERIFIED** |
| 2d | Proposition P6-det (round 2) and its corollary | **VERIFIED** |
| 3 | "all 245 distinct excess cores close by proved criteria" | **VERIFIED WITH FIXES** (wording and scope, §3) |

Nothing was found FALSE. No family in any data set or in my own generation fails a proved
certificate. Every one of the 245 cores has m ≤ f (the maximum m/f is 0.907).

---

## 1. CALBET_J

### 1.1 Lemma J1 — VERIFIED

**Hand check.**
- Terms of (G3) with (A_i\Q)∩B_j ≠ ∅ have a repeated column, so Q ⊇ W := A_i∩B_j.
- W = ∅ is invalid, so the cases are exhaustive:
  - |W| ≥ 3: no term;
  - |W| = 2: Q = W;
  - W = {w}: Q = {w,z} with z ∈ A_i − w, and validity forces w ∉ U;
  - diagonal: Q = T_i.
- In every case |(A_i\Q) ∪ B_j| = n.
- The maximal minors of φ (n × (n+e), rank n) are the Plücker coordinates of the row space V₀^⊥. These
  equal one constant times the complementary Plücker coordinates of V₀, and there are no signs in
  characteristic 2.
- Converse: G(V₀, ·) = 0 lets G descend to an alternating form on k^X/V₀ ≅ k^n.
- U = X leaves only the pair case, and e = 1 gives G's Lemma 1.

**Computed** (`t1_J1.py`, `logs/t1_J1.out`). For each family, the literal M at a random (φ, F) was
compared with c·(formula) for a single global constant c. The kernel was computed by elimination.
- 101 random families from my generator, covering (a,b,e) ∈ {(3,3,1), (3,4,2), (4,4,2), (4,4,3),
  (4,5,2), (5,5,2), (5,5,3), (3,5,3)} and |U| from n−2 up to |X|.
- All 248 stored core entries.
- **0 mismatches.** This covers 37 551 pair entries, **210 singleton-label entries**, 130 467
  entries with |W| ≥ 3, and 6 358 diagonal entries.
- The converse construction (φ with kernel V₀, F(φu, φw) = G(u,w)) was asserted in 15/15 cases.

### 1.2 Theorem J3 (Criterion τ) — VERIFIED

**Hand check.**
- §2.1 vanishing:
  - Q ⊆ K would need a T-pair containing W, which is invalid.
  - Q = {z, v} needs W = {v}. If v ∈ U this is invalid; if v ∉ U then F(p_z, e_v) = 0.
  - Q ⊆ O forces W = ∅.
- The c-vector expansion of §2.2 is right. Write φ(A_i) = e_{A_i∩K} ∧ ∧_{z∈S_i∩O} p_z; this uses
  O ∩ U = ∅, so A_i∩O = S_i∩O. Then ι_F e_L = Σ_{P⊆L, P∈𝒯} g_P e_{L\P}.
- Diagonal: τ_j avoids A_j, so T_j ∩ S′_j = ∅. Then T_j ⊆ S′_j ∪ P forces P = T_j, and the
  coefficient is g_{T_j}·det P[S_j∩O, τ_j] ≢ 0. The size |τ| = |S_i∩O| is automatic off the diagonal.
- The rank step holds: c_i ∈ Im(ι_F : Λ^a → Λ^{a−2}), and its rank equals that of F∧ on Λ^{a−2},
  which is at most g(n, a−2).
- B-side: ι_F on Λ^b is dual to F∧ : Λ^{a−2} → Λ^a (n − b = a − 2). So the bound is the same.
- Coinciding S′_i = S′_j is harmless: it makes bad(i,j) and bad(j,i) both true, so a 2-cycle appears.

**Computed** (`t3_J3.py`, `logs/t3_J3.out`).
- All **26 stored certificates** (`j/logs/crit_tau_cores.jsonl`, 24 A-side and 2 B-side) re-check
  with my code:
  - the shape of τ;
  - 'bad' acyclic;
  - the literal matrix [c_i(S′_j)] is zero off 'bad' and has a nonzero diagonal;
  - rank m.

  This includes `s102_12` and `s300_15`.
- Random regime-α families (e = 2, 3; m ≥ 6; 24 191 families; random τ): **146 291 acyclic
  certificates, 0 failures**. Of these, 128 346 lie in families that have J-items.
- **Counting remark (fix).** The note's "26/47" counts entries, not cores. The 47 regime-α entries
  include the 3 survivors twice (`gN#k` and `sv#k`), and 2 of the 26 certificates are these
  duplicates. The distinct counts are **24 / 44**. The "21 blocks" of the J4 table likewise count the
  survivors' blocks twice: there are 18 distinct blocks.

### 1.3 Theorem J5 — VERIFIED

**Hand check.**
- In characteristic 2, ι_F(α ∧ p) = ι_F α ∧ p + ι_{Gp} α, since ι_F p = 0 and the mixed term is
  Σ_P g_P(p(w)∂_u + p(u)∂_w).
- For j ∈ yx, B_j ∩ O = {x}, so the first term wedges p_x twice.
- In the term Σ_u q_x(u) e_{a_i−u} ∧ e_{b_j} ∧ p_x, only u with (a_i−u) ∩ b_j = ∅ survive.
  - If a_i∩b_j = {w}, this gives q_x(w)p_x(r).
  - If a_i ⊔ b_j = K, every u survives and pairs inside a_i cancel. This leaves
    Σ_{|P∩a_i|=1} g_P p_x(P₁)p_x(P₂).
- On the diagonal, the ι_q term dies because T_i − u meets b_i, and only P = T_i survives.
- The factorisation over the non-J items is valid because every support cycle lies in J.

**Computed** (`t2_J45.py`, four seeds, `logs/t2_J45_s*.out`). Inputs: all 45 regime-α e = 2 core
entries with every K ⊇ U, plus about 6 500 random regime-α families (a, b) ∈ {(3,3), …, (5,6)},
with 𝒯 a random graph or a perfect matching.
- Literal N_K against the closed forms: **119 105 J-entries, 0 mismatches**.
- Non-J diagonal entries g_T π(R_i): 0 mismatches.
- det N_K = Π_{i∉J} N_ii · det Δ: **0 mismatches** over 4 116 (family, K) pairs.

### 1.4 Theorem J4 — VERIFIED

**Hand check.**
- *Step 1.* The support of N_K lies inside D_K, so det N_K = Π_{i∉J} N_ii · Π_C det N_K[C] is a
  polynomial identity. Each factor may then be specialised separately.
- *Special point, diagonal.* g = 0 off 𝒯_C keeps g_{T_i} for i ∈ C. With R_i = {r, s} and r ∈ Σ,
  (p_x∧p_y)(R_i) = p_z(r)p_{z′}(s) + p_z(s)p_{z′}(r) is a nonzero polynomial, whether or not s ∈ Σ.
- *z-arcs.* Every monomial of a z-arc is g_P times p_z at two points (or p_z(r)² when u = r). So (ii)
  kills these entries exactly.
- *z′-arcs* all go from the class with z′ ∈ S to the class with z′ ∈ C. A one-directional bipartite
  digraph is acyclic, so the block is triangular.
- The (tri) and two-sided variants follow by the same argument. In the two-sided variant the two
  diagonal monomials are distinct (r ≠ s), so either orientation suffices.
- **The hypothesis is a finite combinatorial check.** The monomial point sets are explicit from
  (a_i, b_j, 𝒯_C): {u, r} for each T_C-neighbour u of w (pair arc), and P for each P ∈ 𝒯_C with
  |P∩a_i| = 1 (singleton arc). The search space is finite: z ∈ O and Σ ⊆ K.

**Computed** (`t2_J45.py`, own hypothesis checker and own special point).
- **Soundness.** For every cyclic block and **every** (z, Σ) meeting the hypothesis, the literal
  block at the special point was tested.
  - One-sided: **826 571 hypotheses, 0 singular blocks**, 0 non-triangular.
  - (tri): 14 300, 0 failures.
  - Two-sided (400 random (Σ_x, Σ_y) per block): 278 274, 0 failures.
- **Control.** With (i) kept and (ii) dropped, 608 of 9 677 special blocks were singular. So the test
  can see failures.
- **Coverage.** 4 478 cyclic blocks: 4 474 one-sided, 3 (tri), 1 two-sided, **0 uncertified**. J
  reports 77 escapes in 98 197 blocks, which is consistent at this sample size. No generic block
  determinant was zero.
- **Against J's own zero family** (the printed (4,6) family, §4; `t4_alpha_cex.py`). The zero block
  {2,4,6,8} admits **no** certificate of any of the three kinds, as J4 requires. The nonzero block
  {1,5} admits 192 / 192 / 10 240.

**The three survivors** (`t7_survivors.py`, `logs/t7_survivors.out`).
- They are exact copies of `g1#11`, `g2#10` and `g2#14`.
- Each has |U| = n = 8, so K = U is forced, and O = {8, 9} consists of non-U points.
- The cyclic SCCs of D_U are exactly {19,20}, {20,21} and {19,20,21}, as claimed.
- The stated (z = 8, Σ = {0,2}, {2,4}, {1,6}) satisfy (i) and (ii).
- At the special point each block is literally triangular, with nonzero diagonal and det ≠ 0 (3/3
  draws). The generic det N_U ≠ 0.
- **Remark.** In `s102_12` and `s300_11` the 8-arc has **no** monomial at all once g is restricted
  to 𝒯_C. That restriction alone kills it, and Σ is needed only for (i). This is legitimate but
  worth knowing: J4's g-restriction does real work, beyond the choice of Σ.

### 1.5 J §4 (refutation of Conjecture α), spot check

The printed (4,6) family (`t4_alpha_cex.py`) behaves as stated:
- it is literally valid, with |U| = n = 8, 𝒯 a perfect matching and K = U forced;
- det N_U = 0 in **30/30** independent draws, and rank N_U = 8 of 9;
- generic Lemma N holds (5/5);
- Lemma N1⁺ (10 free pairs added to F) gives det ≠ 0 in 5/5, and the W ⊆ K entries still vanish.

The zero is a random-evaluation finding, not a symbolic proof, but 30 draws make it overwhelming. The
(5,6) lifts were not re-checked.

## 2. CALBET_I

### 2.1 Lemma V — VERIFIED

**Hand check.**
- (Gv)_u = v_u⁻¹ Σ_w h_uw.
- Arc identity: X − B_j = (A_i − W) + r_ij and A_j = (X − r_j − B_j) ∪ T_j. Each operation is legal.
- The per-term v-exponent is 1_{r_iσ(i)} − 1_{W_iσ(i)} = (1_{A_σ(i)} − 1_{A_i}) + (1_{r_σ(i)} − 1_{T_σ(i)}).
  It telescopes, so every term carries Π v(r_j)/v(T_j).

**Computed** (`t8_lemmaV.py`, `logs/t8_lemmaV.out`).
- Method: random full-support v and random h ∈ 𝒵 (triangles through one vertex), then
  G = h/(v⊗v), my own (φ, F) (asserted φv = 0 and F(φu, φw) = G(u,w)), and the literal (G3) matrix.
- The checks were Lemma 1 entrywise and det M_lit = c^m Π v(r_i)/v(T_i) det H(h).
- Families:
  - **all 136** (3,4,6) PM, U = X families, by my own exhaustive enumeration (the count equals round 3);
  - 46 random families (PM and non-PM, up to (4,7) and (5,6));
  - 41 from `sat.jsonl`;
  - 200 from G's `adv_odd`, `adv_even` and `adv_pm_only` and I's `new_sat`;
  - the 4 N1 counterexamples.
- Result: **427 / 427 equal, 0 entry mismatches.**

### 2.2 Theorem D′ — VERIFIED

**Hand check.**
- h_ε ∈ 𝒵 at w ∈ K, at x and at x′ (each β_Q is counted twice).
- *Lemma D1.*
  - Labels are non-T. Pairs inside K carry h only on T-pairs, so a nonzero label meets P.
  - The four (in, out) cases are right; they use that 𝒯 is a matching, so x ∈ T_i ⇒ T_i = P.
  - Π→Π arcs are excluded because |A∩B| ≥ 3. α→α and β→β arcs are excluded.
- *Lemma D2.* The counts #x-arcs = |α∩C| + #(Π→β), |Π∩C| = #(Π→β) + #(Π→α) and
  |α∩C| = #(Π→α) + #(β→α) give an order of exactly |Π| + #(β→α). This needs the leading coefficients
  of the order-0 entries (β_Q, β_T) and of the order-1 entries (a′_u, σ) to be nonzero, which they are.
- *Theorem.* The ε^{|Π|} coefficient is Π_o β_T · det M_0(x). Then Lemma V applies with any
  full-support v, followed by Lemma 1 and (G3) + Lemma R.

**Computed** (`t9_Dprime.py`, `logs/t9_*.out`).
- **The heart of D′, checked exactly.** det H(h_ε) was computed as a polynomial in ε by exact
  interpolation over m+1 points.
  - Coefficients below |Π| vanish, and the ε^{|Π|} coefficient equals Π_o β_T · det M_0(x) at the
    same (a′, β).
  - Result: **36 176 / 36 176** orientations. Inputs: the exhaustive (3,4,6) set; 501 saturated
    (`sat`) and 318 new saturated (`new_sat`) families with m ≤ 40; 1 294 from `adv_pm_only`;
    3 317 random PM families.
  - *Control:* keeping the β→α entries changes det M_0 in 21 242 cases. So dropping them is
    essential, and the test is sensitive.
- Lemma D1: no o-item on a support cycle, 0 violations. h_ε ∈ 𝒵 in all 50 866 orientations.
- det M_0(x) ≢ 0 held **for every x** in all 501 + 318 saturated families sampled. In 2 random
  non-saturated families one x fails, consistent with I's 7 a = 4 exceptions. Some x works in every
  family.

### 2.3 Subclasses — VERIFIED

- **Theorem D.** a′ = e_{w0} gives σ = 1, and D_0(x, w0) acyclic gives a triangular M_0 with a
  diagonal of 1s and β's.
- **(D-wf).**
  - a-arc tails lie in Π∪α, where x′ ∈ B; heads lie in Π∪β, where x′ ∈ A. So the hypothesis kills
    every a-arc.
  - The b-arcs (Π→α, β→Π) alone are acyclic.
  - It contains Q♯⁺, and **strictly**: (D-wf) holds in 329 of the 501 sampled *saturated* families,
    which have no free pair.
- **(SS).** The triangle x-u-ū and the 4-cycle x-s̄-s-x′ give Theorem C's (i). This was checked
  combinatorially for every (P, x, s): 0 failures.
- **Computed.**
  - D_0 acyclic ⇒ det M_0(x, w0) ≠ 0: 122 164 / 122 164.
  - (D-wf) ⇒ D_0 acyclic: 67 944 / 67 944.
  - (SS) acyclic ⇒ det H ≠ 0 at a Theorem C point (generic h on the cycle space of 𝒯 ∪ E): 41 119,
    0 failures.
- **Coverage on the saturated sample:** (D-wf) 66 %, (D0) 97.2 %, (SS) 97.2 %, D′ 100 %. This is
  consistent with I's 68 % / 97.6 % / 97.6 % / 100 % on all 8 018.

### 2.4 Proposition P6-det — VERIFIED

**Hand check.**
- g ∈ 𝒵 because each triangle x-w-x′ is balanced.
- With o_P = ∅, a label inside K touching Π forces the other end into o. α→β and β→α labels contain
  x and x′ respectively.
- α→α labels equal (A−x)∩(B−x′), so the split matrices appear with the same labels.
- A moved Π item costs an extra P-labelled in-arc from a non-Π tail. Mixing α and β costs a P-label.
- Corollary: Lemma 1 / Lemma V hold for α′ and β′ on K, because their labels inherit size ≥ 2 and
  |A′∪B′| = |K| − 1. U = K is not needed. Lemma N does not depend on the ground set, so split families
  with unused points of K cause no issue.

**Computed** (`t10_p6det.py`, `logs/t10_p6det.out`). Input: 10 851 families of `adv_pm_only`, of
which 3 985 have a P with o_P = ∅ (7 970 orientations).
- Exact ε-polynomial: lower coefficients vanish and the ε^{|Π|} coefficient equals
  (Σa)^{|Π|} det H_{α′}(h_K) det H_{β′}(h_K) in **7 970 / 7 970** orientations.
- 15 956 split families were literally valid.
- *Control:* the same identity tried on P with o_P ≠ ∅ fails in 7 557 / 7 557. So o_P = ∅ is
  genuinely needed.
- Two first-draw zeros of the lowest coefficient (m = 3) were random; they were nonzero on all
  redraws.

*Not refereed:* Remark W. It is not used anywhere.

## 3. "All 245 distinct excess cores close by proved criteria" — VERIFIED WITH FIXES

**Own computation from the data files** (`t5_cores.py`, `t6_md2.py`, `t7_survivors.py`;
`logs/t5_cores.jsonl`).
- The 248 entries have **245 distinct** families. The 3 duplicates are survivor = generated core.
- All 245 are literally valid, and all have m ≤ f.

| closure | stored (171) | gen1 (44) | gen2 (30) | total |
|---|---|---|---|---|
| Theorem O′, whole family (own exhaustive search over n-sets K; each confirmed by det N_K ≠ 0) | 169 | 42 | 27 | **238** |
| P6 (`g1#17`, `g2#18`; P = {0,1}) | 0 | 1 | 1 | **2** |
| MD_2 (`st#0`, `st#70`; own CP-SAT, re-checked part by part) | 2 | 0 | 0 | **2** |
| J4 (the survivors `g1#11`, `g2#10`, `g2#14`) | 0 | 1 | 2 | **3** |

- O′ is never needed on SCC blocks: whenever the whole family fails O′, its blocks fail too.
- **P6 details.** I_P is a Bollobás (3,3) system with |I_P| = 15 and 17. The deleted classes are
  literally valid (4,4) families of sizes 9 + 13 and 10 + 11.
- **MD_2 details.** Both parts of type (4,4) and both parts of type (5,3) / (3,5) are literally valid.
  The bounds are 14 + 14 + 6 + 6 = 40 < 48.
- **The P6 and MD_2 closures are unconditional here.** Every part has min(a,b) ≤ 4, so it is bounded
  by Bollobás (a = 3) or Theorem 4 (a = 4). No induction hypothesis is used.
- In addition, the generic literal det M ≠ 0 holds for **245 / 245** cores.

**Fixes.**
1. *State why the bound-level closures are unconditional.* P6 and MD_2 are reductions that assume the
   conjecture at smaller a+b. On these cores every part has a ≤ 4, so they close outright. The note
   should say this rather than "proved criteria" without qualification.
2. *Scope.* For a finite list, "closes by a proved criterion" is weaker than it sounds. An exact
   nonzero evaluation of det M at one point is already a complete proof of m ≤ f for that family,
   and it holds for all 245. The real content of J4 is that it gives a structural, family-free
   certificate. Neither statement closes Hole 2 (|X| ≥ n+2) in general, and J's own Outcome
   ("OPEN") is the correct reading.
3. *Counting.* Use distinct counts (24/44 for J3, 18 distinct blocks for J4), as in §1.2.

## 4. Status of the chain after this round

- The three survivors no longer depend on the Proposition E solver: J4 proves them.
- Hole 1 (saturated PM, |X| = n+1) now reduces to **Conjecture D′**, via Theorem D′ (verified). Every
  sampled saturated family satisfies it for every x. It is unproved.
- Hole 2 (|X| ≥ n+2) is still **OPEN** as a class. Proved sufficient conditions: H1, O/O′, P6, MD_k,
  J3, J4 (regime α, e = 2), and J5 as a reduction.
- Two failures are confirmed: Conjecture α (K ⊇ U always works) is false, and regime β has no general
  argument.

## Files (`compute/calbet/referee4/`)

| file | content |
|---|---|
| `r4lib.py` | GF(2^16) (new modulus), det / rank / nullspace, families, validity, literal (G3), N_K point, SCCs, loaders |
| `gen.py` | own greedy random valid-family generator |
| `jtools.py`, `itools.py` | own implementations of the J and I objects |
| `t0_self.py` | field and linear-algebra self-test; core statistics and duplicates |
| `t1_J1.py` | Lemma J1 |
| `t2_J45.py` | Theorems J5 and J4 (soundness, coverage, control) |
| `t3_J3.py` | Theorem J3 (stored certificates and random families) |
| `t4_alpha_cex.py` | J §4 (4,6) family, N1⁺, J4 on the zero block |
| `t5_cores.py`, `t6_md2.py`, `t7_survivors.py` | item 3 |
| `t8_lemmaV.py` | Lemma V (including the exhaustive (3,4,6) PM enumeration) |
| `t9_Dprime.py` | Theorem D′, Lemmas D1/D2, D, (D-wf), (D0), (SS) |
| `t10_p6det.py` | P6-det |
