# Referee report: the two-families conjecture with |A_i ∩ B_i| = 2 (notes/CALBET.md, notes/CALBET_C.md)

Independent referee pass. I re-derived every proof by hand and wrote my own checker,
`compute/calbet/referee/`. It shares no code with the agents' scripts and uses only their stored
families as extra test inputs. All logs are in `compute/calbet/referee/logs/`.

**Bottom line.**

- No item is false.
- No item has a gap that affects a proved statement.
- Three wording-level fixes are recorded below (items 2, 6 and 7), plus one scope remark.
- The conjecture itself remains **open**. What is proved is a list of special cases together with
  two sufficient conditions (Lemma N, Lemma N1), and both are strictly stronger than the conjecture.

## 0. Statement (checked against both sources)

- arXiv 2310.18163, Problem 3, Conjecture 3.2, and arXiv 2409.07216, §30.4, carry identical text.
- Hypothesis:
  - b ≥ a ≥ 2;
  - |A_i| = a, |B_i| = b and |A_i∩B_i| = 2;
  - "A_i ∩ B_j ⊄ A_k ∩ B_k for all i, j, k ∈ I with i ≠ j".
- So k ranges over all of I, **including k = i and k = j**. CALBET.md states this correctly.
- Bound: |I| ≤ f(a,b) = Σ_{c=2}^{a} 2^{c−2} C(a+b−2c, a−c).
- Control for the weaker reading ("i, j, k distinct"): the triangle family A_i = B_i ∈ {01, 12, 02}
  is weak-valid with m = 3 > f(2,2) = 1 (`t4_adversarial.json`, part b). So under that reading the
  bound is false, as the notes say.
- Both sources also assert uniqueness of the equality case in Bollobás's theorem. This matters
  for Theorem 4.

## Verdicts

| # | item | verdict |
|---|---|---|
| 1 | I1, I2 (f = g, alternating sum) | **VERIFIED** |
| 2 | Theorem R (q² = 0, identity submatrix, Lemma R) | **VERIFIED WITH FIXES** (wording/scope only) |
| 3 | Theorem 4 (a = 4, every ground set) | **VERIFIED** (uniqueness true as used; references below) |
| 4 | Theorems U, U* | **VERIFIED** |
| 5 | Theorem C1 | **VERIFIED** (one scope remark on combining with SCC blocks) |
| 6 | Theorem O′ and Cor. O1 | **VERIFIED WITH FIXES** (wording only) |
| 6b | Theorem O3 | **VERIFIED** |
| 7 | Reduction to Lemma N / Lemma N1 | **VERIFIED** (sufficiency only; not an equivalence) |

## 1. Identities I1, I2 — VERIFIED

Notation: n = a+b−2, k = a−2.

- **I1.** The c = 2 term of f(a,b) is C(n−2, k). Shifting c → c+1 in the rest gives
  2 f(a−1, b−1), whose parameters are n−2 and k−1.
- **I2.** Apply Pascal twice: C(n,m) = C(n−2,m) + 2C(n−2,m−1) + C(n−2,m−2).
  - Substituted into g(n,k), the outer two sums telescope to C(n−2,k).
  - The middle sum is 2 g(n−2, k−1).
  - The base case is g(n,0) = 1 = f(2,·). The recursion stays inside b ≥ a.
- **Gap.** C(n,k) − g(n,k) = g(n,k−2) is immediate from the alternating sum.
- **Computed** (`t1_ident_lemmaR.json`): I1, I2 and the gap identity hold for all 2 ≤ a ≤ 39 and
  a ≤ b ≤ 44.

## 2. Theorem R — VERIFIED WITH FIXES

**q² = 0.**

- R = GF(2)[x_v]/(x_v²) is the exterior algebra over GF(2), and it is commutative.
- (x^P)² = 0, and each cross term x^P·x^{P′} appears twice.
- Computed: 200 random q, all with q² = 0.

**Identity submatrix.**

- The entry (A_i, S_j) of D_q is #{P ∈ 𝒯 : P ⊔ S_j = A_i} mod 2. Only P = A_i\S_j is possible,
  so the entry is [S_j ⊆ A_i and A_i\S_j ∈ 𝒯].
- In the restricted case A_i\S_j = A_i∩B_j. So for i ≠ j an entry 1 is exactly a violation of
  condition 2.
- The A_i are distinct (k = j) and the S_i are distinct (k = i), so this really is an m×m
  identity submatrix.
- Computed: holds on the tightness examples and on greedy restricted families for 3 ≤ a ≤ 6.

**Lemma R.**

- ω_gen² = 0 gives im(ω∧ on Λ^{k−2}) ⊆ ker(ω∧ on Λ^k), hence r_k + r_{k−2} ≤ C(n,k).
- Rank is lower semicontinuous under specialisation and invariant under field extension. So
  r_{k−2}(ω_gen) ≥ r_{k−2}(q′), where q′ is the 2-form of any valid restricted family.
- **The tightness example, checked by hand** (my own case analysis):
  - Write P_c = {2c−3, 2c−2}. An item (c, A) has A ⊇ P_c, exactly one point of each P_d with
    d < c, and B = ([n]\A) ∪ P_c, so T = P_c.
  - A determines c, so distinct items have distinct A.
  - For items (c, A) and (c′, A′) we have A∩B′ = (A\A′) ∪ (A∩P_{c′}). Suppose this lies inside some P_e.
    - c′ = c forces e = c and A\A′ ⊆ P_c ⊆ A′, so A\A′ = ∅.
    - c′ < c forces e = c′ and A\A′ ⊆ A∩P_{c′} ⊆ A′, so again A\A′ = ∅.
    - c′ > c: A′ misses one point u ∈ P_c, so e = c. Then A∩P_{c′} = ∅ and A\A′ = {u}, so
      |A′\A| = 1. But P_{c′} ⊆ A′ \ A has 2 points, a contradiction.
  - So the example is valid. The count is Σ 2^{c−2} C(n−2c+2, a−c) = f(a,b).
  - At parameters (a−2, b+2) it gives r_{k−2}(ω_gen) ≥ g(n,k−2). Hence r_k ≤ C(n,k) − g(n,k−2) = g(n,k).
- **Computed:**
  - The example is valid, restricted and of size f for all 2 ≤ a ≤ 7, a ≤ b ≤ 10.
  - Generic ranks over GF(2^16) satisfy r_k ≤ g(n,k) for all n ≤ 10, k ≤ 4. There is equality whenever k+2 ≤ n−k,
    which is the range used.
  - Over GF(2), all 2^15 graphs on 6 vertices give max rank 6 (k = 1) and 14 (k = 2), equal to g.
  - 300 random graphs with n ≤ 10 never exceed g.
  - rank(D_q) = g on the tightness examples (4,4), (4,5), (5,5), (5,6), (6,6).
  - **Control:** in characteristic 10007 with signs, the rank of ω∧ exceeds g, e.g. (n,k) = (6,2)
    gives 15 > 14 and (8,3) gives 56 > 48. So characteristic 2 is essential, and the proof uses it
    correctly.

**Fixes (wording/scope only).**

- (i) Lemma R is stated for every (n, k), but the proof uses the example at (a′, b′) = (k, n−k+2).
  That needs b′ ≥ a′, i.e. n ≥ 2k−2.
  - Every use has n = a+b−2 and k = a−2, so n − 2k + 2 = b−a+4 > 0.
  - So the statement should carry "for n ≥ 2k−2", or note that this is the only range used.
- (ii) For a = 4 the example at (2, b+2) is the one-item family; the needed fact is just r_0 ≥ 1.
  For a = 3 Lemma R is trivial. CALBET.md says "a ≤ 3 trivial", which is fine. It could also say
  that a = 4 uses only r_0 ≥ 1.

## 3. Theorem 4 (a = 4) — VERIFIED

- **Bollobás bound.** Take k = i in condition 2. Then S_i ∩ B_j = (A_i∩B_j)\T_i ≠ ∅ for i ≠ j and
  S_i ∩ B_i = ∅. So (S_i, B_i) is a uniform Bollobás system of type (2, b), and
  |I| ≤ C(b+2, 2) = f(4,b) + 1. I checked f(4,b) = (b²+3b)/2.
- **Uniqueness of the equality case: true as used.**
  - Bollobás, "On generalized graphs", Acta Math. Acad. Sci. Hungar. 16 (1965) 447–452.
  - The equality characterisation is stated:
    - in Scott–Wilmer, arXiv:1907.06019, Thm 4.1, for the weighted (non-uniform) version: "if
      equality is achieved, then there is some finite set S and 0 ≤ a_0 ≤ |S| such that the A_i are
      the subsets of S of size a_0 and B_i = S \ A_i";
    - in Yu–Zhang, arXiv:1911.07011, Thm 1.1, for the uniform version, attributed to Bollobás.
  - Both sources of the conjecture state it too.
  - The skew version has many extremal families, but the skew version is not used here.
  - The uniform non-skew (2, b) case is exactly the case needed.
- **Independent SAT check** (`t2_bollobas_unique.jsonl`). I searched for an extremal (s,t) system
  of size C(s+t, s) that does not lie inside any single (s+t)-set. The search was UNSAT for:
  - (2,2) with N = 5, 6;
  - (2,3) with N = 6, 7;
  - (2,4) with N = 7, 8;
  - (2,5) with N = 8;
  - (1,3) with N = 5;
  - (3,3) with N = 7.
- **Equality case ⇒ restricted.**
  - All S_i are the 2-subsets of a (b+2)-set X, and B_i = X\S_i.
  - T_i ⊆ B_i ⊆ X, so every set lies in X, which has n = b+2 points. Theorem R then gives the
    contradiction m ≤ f < C(b+2, 2).
- **Direct contradiction, checked.**
  - Take any pair P and put Q = T_P. Then T_P ⊆ X\P, so Q ≠ P is an index.
  - A_P ∩ B_Q = (P ∪ T_P) ∩ (X\T_P) = P.
  - Validity therefore forbids P ∈ 𝒯. Taking P = T_{P′} for any P′ is absurd.
- **Machine cross-check at (4,4) on N ≤ 8.**
  - A plain SAT search for a size-15 family on N = 7 timed out at 175 s, because there is no
    symmetry breaking (`t2_conj_4_4_7_15.json`).
  - The chain above can be checked instead. A size-15 valid family on ≤ 8 points gives a size-15
    (2,4) Bollobás system on ≤ 8 points. By my SAT check that system lies on 6 points, and
    Theorem R finishes.
  - My SAT does find size 14 on N = 7 (positive control), and the solution was re-validated.

## 4. Theorems U and U* — VERIFIED

**Theorem U.**

- G is the generic Tutte matrix of 𝒯, which is alternating in characteristic 2.
- Over the infinite field GF(2)(t), write G = Ψᵀ J Ψ with Ψ of full row rank 2s (symplectic basis).
- Rows of G outside U are zero. Since Ψᵀ is injective, this forces Ψe_x = 0 for x ∉ U. So the
  columns indexed by Y_i ⊇ U span K^{2s}, and 2s ≤ |U| ≤ n.
- A generic Ω completes each Φ_{Y_i} to an invertible matrix. This is finitely many open
  conditions over an infinite field.
- Then F(φu, φv) = G_uv vanishes on every pair outside 𝒯. By (G4), every cross term of M dies:
  - terms with Q ∈ 𝒯 die by validity;
  - terms with Q ∉ 𝒯 die because G_Q = 0.
- So M is diagonal with M_ii = t_{T_i} det Φ(Y_i) ≠ 0.

**Theorem U*.**

- Row x of G corresponds bijectively to the vector Ψe_x, because JΨ has full row rank.
- So "rows Y_i∩U span the row space of G" is exactly "Ψ_{Y_i} has rank 2s", and it also gives
  2s ≤ n.
- The rest of the proof of U goes through unchanged.

**Computed.** I implemented the symplectic decomposition and the whole construction. On every
family satisfying U* the checks gram_ok, M diagonal and M nonsingular all passed. These were
117 stored families, 17 generated ones and 15 families forced to have U ⊆ Y_i on non-restricted
ground sets with |U| = 4–6 (`t4_adversarial.json`, part d).

## 5. Theorem C1 — VERIFIED

- With ω = Σ_{P∈𝒯} λ_P φ(P), the entry M′_ij is a sum of λ_P·det φ(S_i ∪ P ∪ C_j) over P pairwise
  disjoint from S_i and C_j. Any repeated vector kills a term.
- So M′_ij ≢ 0 forces i = j or i → j.
- M′_ii contains λ_{T_i} det φ(Y_i). The other terms carry other independent λ's, so M′_ii ≢ 0.
- If D is acyclic, a topological order makes M′ triangular, and det M′ = Π M′_ii ≢ 0.
- M′ factors through ω∧ : Λ^k → Λ^{k+2}, so Lemma R gives m ≤ g.
- **Validity is indeed not used.** I tried to break this:
  - I grew **invalid** families greedily, keeping D acyclic. They never exceeded g:
    (3,3) 4/4, (3,4) 5/5, (4,4) 11/14, (5,5) 25/48. In each case rank M′ = m.
- "Contains Theorem R" is correct. In the restricted case an arc i → j forces
  P = A_j∩B_i ∈ 𝒯, which violates validity for the pair (j, i).
- **Computed:**
  - On all 392 stored and generated families, M′ vanishes off the arcs.
  - rank M′ ≤ g on all of them.
  - det M′ ≠ 0 on all 296 families with acyclic D.
  - Prop. M′ is confirmed independently: rank M′ = 2 of 3 on the two L3 cyc families.
- **Scope remark.**
  - C1 certifies det M′, not det M. So C1 cannot be applied to a single strong component of the
    M-support and then combined with O′/O3 certificates on other components.
  - CALBET_C §9 speaks of "SCC-block combinations with C1". This should read "C1 for the whole
    family, or SCC combinations of R/U/O′/O3 blocks".
  - I checked the coverage code: it uses C1 only for whole families, so the reported counts are
    unaffected.

## 6. Theorem O′ and Corollary O1 — VERIFIED WITH FIXES

**Set-up.** φ|_K = id, ψ generic outside K, and F graded by 𝒯_K-variables. Every term of M_ij has
exactly one F-factor. The 𝒯_K-degree-m part of det M is therefore det M^(1), where M^(1) is the
𝒯_K-part of M, i.e. M with F specialised to Λ_K.

**Diagonal entries.** M_ii = F(φT_i)·det φ(Y_i).

- det φ(Y_i) = ± det ψ[K\Y_i, Y_i\K], which is ≢ 0.
- The 𝒯_K-part of F(φT_i) is nonzero exactly under hypothesis (a):
  - F_{T_i} if T_i ⊆ K;
  - Σ_{r : rv ∈ 𝒯_K} ψ_r(y) F_rv if T_i = {y, v} with v ∈ U_K;
  - Σ_{rs ∈ 𝒯_K} (ψ_r(y)ψ_s(y′) + ψ_s(y)ψ_r(y′)) F_rs if T_i ∩ K = ∅. This is nonzero in
    characteristic 2 because r ≠ s.

**Cross entries: do they reach full grade only along arcs, and does validity forbid every other
case?** Yes. A term needs Q ⊆ A_i, |Q| = 2 and Q ⊇ A_i∩B_j; otherwise there is a repeated
vector. The three possible positions of Q are exhaustive.

- **Q ⊆ K.** Then F(φQ) = F_Q, and this is a 𝒯_K-variable only if Q ∈ 𝒯. But Q ∈ 𝒯 together with
  Q ⊇ A_i∩B_j violates validity. So there is no contribution.
- **Q = {y, v}, y ∉ K.** The 𝒯_K-part is Σ_r ψ_r(y)F_rv, which needs v ∈ U_K ⊆ U.
  - A_i∩B_j ⊆ {y, v}. The options ∅ and {v} are both in the down-set of 𝒯, hence forbidden.
  - So y ∈ A_i∩B_j, which is an arc.
- **Q ⊆ X\K.** A_i∩B_j ≠ ∅ (∅ is forbidden) and A_i∩B_j ⊆ Q lies outside K, which is an arc.
- Hence M^(1)_ij ≢ 0 with i ≠ j implies i → j in D_K.
- If D_K is acyclic, every π ≠ id uses a cycle, so det M^(1) = Π M^(1)_ii ≢ 0.

**Computed** over 2330 (family, K) pairs on 392 families:

- no off-arc nonzero class coefficient of N_K;
- every pair satisfying O′'s hypotheses (987) has det N_K ≠ 0.

**Corollary O1.**

- K = X − x with x ∉ U, so U ⊆ K and condition (a) is automatic.
- An arc needs x ∈ A_i∩B_j. Since x ∉ U, this means x ∈ S_i and x ∈ C_j.
- S_i ∩ C_i = ∅, so no vertex has both an in-arc and an out-arc. Hence there are no paths of
  length 2 and no cycles.
- Computed: O′'s hypothesis held for K = X − x on all 151 applicable families
  (stored, generated and part e of `t4_adversarial.json`).

**Fixes (wording).**

- (i) CALBET_C §8 says "det N_K is the 𝒯_K-top part of the generic det M". Precisely, it is the
  𝒯_K-top part of det M **after the specialisation φ|_K = id**. Either way N_K is a
  specialisation of M, which is all that is needed.
- (ii) The remark that the outside point "may now lie in U" is harmless but unnecessary. The arc
  condition (A_i∩B_j) \ K ≠ ∅ already covers {y}.

## 6b. Theorem O3 — VERIFIED

**Class sets.** L_ij ⊇ true 𝒯_K-support of N_ij, by the same three-case analysis as in item 6.
Q ⊆ K contributes nothing by validity. A Q with one point v in K contributes only classes
containing v. A Q disjoint from K contributes any class.

- For the diagonal, L_ii equals the true support exactly. The coefficients are those listed in
  the proof's step 3, and all of them are nonzero.
- So W_ii is exact, and W_ij (i ≠ j) can only over-estimate.

**Is the top graded part of det M exactly the product of the diagonal top parts?** Yes, with one
precision.

- Grade the λ-monomials by w (equivalently, specialise to N_K and then grade). Every
  (π, class-choice) term has weight ≤ Σ_i W_{iπ(i)}.
- For π ≠ id this is < w* := Σ_i W_ii, by strict uniqueness.
- So the weight-w* component of det N_K comes only from π = id with a top class in every factor.
  It equals Π_i top_w(N_ii).
- **The precision:** top_w(N_ii) = Σ_{c ∈ L_ii, w(c) = W_ii} λ_c·coef_c can be a *sum* when several
  classes tie at the maximum. It is still a nonzero polynomial, because distinct λ-monomials
  carry nonzero ψ-coefficients. A product of nonzero polynomials is nonzero, so det N_K ≢ 0.
- Strictness of the uniqueness is essential: a tie would let other permutations contribute at
  weight w*.
- O′ is the special case of O3 with acyclic arcs, because L_ij ≠ ∅ forces an arc (item 6).

**Computed:**

- 0 violations of L_ij ⊇ support and 0 of L_ii = support, over 2330 (family, K) pairs.
- 1053 pairs were certified by random integer weights in {0,1,2,3}. Uniqueness was checked by
  re-solving the assignment problem with each diagonal cell forbidden. All 1053 have
  det N_K ≠ 0.

## 7. Reduction to Lemma N and Lemma N1 — VERIFIED (sufficiency only)

**Lemma N ⇒ conjecture.**

- (G3): M_ij = ⟨ι_F φA_i, φB_j⟩, so rank M ≤ rank(ι_F : Λ^a → Λ^{a−2}).
- That map is the transpose of F∧ : Λ^{a−2}V* → Λ^a V*, whose rank is ≤ g(n, a−2) by Lemma R.
  Then I2 converts g(n, a−2) to f(a,b).
- The char-2 expansion Σ_Q F(φQ) det φ((A_i\Q) ∪ B_j) is the meet formula without signs.
- If M is nonsingular for some (φ, F), then m ≤ f.
- Computed: rank M ≤ g on random **invalid** item sets as well, which is a pure (G3) + Lemma R
  test. For example, at (5,5,9) with m = 70 the rank is 48 = g.

**Lemma N1 ⇒ Lemma N.** N_K is M specialised at φ|_K = id and F = Λ_K, so det N_K ≢ 0 implies
det M ≢ 0.

**SCC reduction.**

- Entries with |A_i∩B_j| ≥ 3 vanish identically, so M is block-triangular and det M = Π det M[C].
- Each block is the M of a valid sub-family, since validity is hereditary.
- Different blocks may use different certificates, because the product of nonzero polynomials is
  nonzero. This is valid for R, U, O′ and O3 blocks, but not for C1 (see item 5).

**Caveat.**

- Lemma N and Lemma N1 are strictly stronger than the conjecture. A family with det M ≡ 0 would
  not refute the conjecture.
- The conjecture therefore remains open beyond the proved classes:
  - restricted ground set;
  - a ≤ 4;
  - U and U*;
  - C1;
  - O′/O1, O3 and their SCC combinations.

**Lemma N evidence** (computed; weak, as the notes themselves say):

- rank M = m on all 344 stored families and all 48 generated ones.
- Exhaustive with item 0 fixed (the symmetric group is transitive on items), with no zero det M
  after retries:
  - every valid family with m ≤ 3 at (4,4,7) (38,186 triples) and (4,4,8) (214,140 triples);
  - every one with m ≤ 4 at (3,3,5–7) and (3,4,7);
  - every one with m ≤ 2 at (4,5,8) and (5,5,9).

## Computation summary (`compute/calbet/referee/`)

- `rgf.py`: GF(2^16) arithmetic, det, rank and inverse (self-tested).
- `rfam.py`: families, the literal validity check (all k) and an O(m²) down-set check (cross-checked
  against each other), the source's example and generators.
- `rmat.py`:
  - meet-form M;
  - M′;
  - N_K with class coefficients, O′ arcs, condition (a) and O3 class sets;
  - the Theorem U symplectic construction.
- `t1_ident_lemmaR.py`: identities, Lemma R, q², identity submatrix, odd-characteristic control.
- `t2_bollobas.py`: SAT checks of Bollobás uniqueness and of the (4,4,7) search.
- `t3_theorems.py`: per family, checks G4, Lemma N, U/U*, C1, O′, O3 and O1.
  - Results are in `logs/t3_stored.jsonl` (344 families) and `logs/t3_generated.jsonl` (48 families).
  - `summarize.py` reports **0 violations** on both.
- `t4_adversarial.py`: C1 without validity, the quantifier control, rank M ≤ g on invalid sets,
  forced-U families, Cor. O1.
- `t5_exhaustive.py`: exhaustive small families.
- Every zero determinant was re-tested with fresh randomness, which is the standard
  Schwartz–Zippel safeguard. A nonzero evaluation proves ≢ 0.
