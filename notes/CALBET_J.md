# Calbet two-families conjecture: the excess cores |X| ≥ n+2 (agent J)

Notation as in CALBET.md, CALBET_E–H.md: n = a+b−2, T_i = A_i∩B_i, S_i = A_i\T_i, C_i = B_i\T_i,
Y_i = A_i∪B_i, R_i = X\Y_i, 𝒯 = {T_k}, U = ∪𝒯, ↓𝒯 = {∅} ∪ {{u} : u ∈ U} ∪ 𝒯, excess e = |X|−n.
For an n-set K ⊆ X, O = X\K ("outside points"), and N_K is the 𝒯_K-top meet matrix of Lemma N1
(CALBET_C §8): φ = identity on K, φ(z) = p_z ∈ k^K for z ∈ O, F = Σ_{P∈𝒯_K} g_P e_P^*. A nonzero
value of det N_K is a nonzero value of det M, so it gives m ≤ f (Lemma N ⇒ bound, refereed).
Code and logs: `compute/calbet/j/` (logs use relative names only). Random evaluations are over the
referee-3 field GF(2^16) (`referee3/r3lib.py`, imported, not modified).

**Regime α**: |U| ≤ n, K ⊇ U, so every outside point is a non-U point. **Regime β**: |U| > n.
Of the 248 excess cores (H's 171 stored, 74 generated, 3 survivors) 47 are in regime α
(|U| = n or less), 74 have |U| = n+1 and 127 have |U| = n+2.

## Outcome: **OPEN**, with **PROVED classes** and one refuted conjecture; no counterexample to the bound

1. **Lemma J1** [proved by hand] (§1): the excess-e meet formula. For U = X it is exactly G's
   Lemma 1 with v replaced by the Plücker vector π of an e-dimensional kernel:
   M_ij = G(W_ij)·π(X\(A_i∪B_j)) (|W_ij| = 2), 0 (|W_ij| ≥ 3), M_ii = G(T_i)·π(R_i).
   This is the "multi-kernel" of idea (1).
2. **Regime α structure** [proved] (§2): N_K = C·B̃ (c-vectors against coordinate tests); an
   off-diagonal entry vanishes unless S_i∩C_j∩O ≠ ∅; every cycle of the support lies in the set J
   of items with outside points on both sides; items of one "type" (S_i∩O, C_i∩O) never interact.
3. **Theorem J3 (Criterion τ)** [proved] (§2.3): a coordinate-test c-independence certificate.
   Certifies 26/47 regime-α cores, including survivors `s102_12` and `s300_15`.
4. **Theorem J5 (e = 2 reduction)** [proved] (§3): in regime α with e = 2,
   det N_K = Π_{i∉J} g_{T_i}π(R_i) · Δ, where Δ is an explicit **validity-free "split block"**
   determinant: diagonal blocks are diagonal, the cross entries have closed forms (pair arc
   q_x(w)p_x(r); singleton arc Σ_{P crossing a'_i} g_P p_x(P)p_x(P̄)). Checked against the literal
   meet matrix on every block tested (98 197 blocks, 0 mismatches).
5. **Theorem J4 (support certificates)** [proved] (§3.3): if, in each SCC block, the vector of one
   outside point can be supported on a set Σ meeting every R_i so that every monomial of that
   point's arcs leaves Σ (or the surviving arcs are acyclic; or a two-sided version), then
   det N_K ≢ 0 and m ≤ f. The hypothesis is purely combinatorial.
   - **All three of H's survivors are now proved** by J4 (K = U, z = 8, Σ = {0,2}, {2,4}, {1,6}),
     checked end to end on the literal meet matrix (`logs/e2e_survivors.out`). So all 245 distinct
     excess cores (248 entries; the survivors are copies of 3 generated cores) now close by proved criteria (H's O′/MD_2/P6 closures plus J4).
   - On 98 197 cyclic SCC blocks (all regime-α e = 2 cores and 27 087 random families) J4
     certifies 98 120; **77 blocks (47 families) escape every support version**.
6. **Conjecture α ("every K ⊇ U works") is FALSE** (§4) [computed, exact]: valid e = 2 families
   with 𝒯 a perfect matching of U and det N_K ≡ 0 for K ⊇ U (4/4 random draws zero) exist at (4,6)
   (m = 9, |U| = n = 8) and at **(5,6)** (m = 11, 15). It held on 170 028 random regime-α families and all 47 regime-α cores before the
   abstract-block search found these. Generic Lemma N holds for them (and a = 4 is Theorem 4), and
   **adding the free pairs of K to the support of F certifies all three** (Lemma N1⁺, §4). The
   perfect-matching obstruction of Hole 1 reappears in regime α.
7. Regime β (§5): N1 failures occur only for K whose outside points are all T-points; my
   "mixed" conjecture (any K with a non-U outside point works) is refuted by random families.

Pre-registered outcome: **OPEN** — with "PROVED another class" (Theorems J3, J4, J5 as above,
which close the three survivors) and the sharpest statement in §6. No reduction of |X| ≥ n+2 to
|X| = n+1 was found, and no counterexample to the bound.

---

## 1. Lemma J1: the meet matrix at excess e

**Lemma J1** [proved by hand]. Let |X| = n+e, φ : k^X → k^n surjective with kernel V₀ (dim e), F a
2-form on k^n and G(u,w) = F(φu, φw). Let π be the Plücker vector of V₀ (π(R) = det of a basis of V₀
on the coordinates R, |R| = e). Then for a valid family, up to one global nonzero constant:

- i ≠ j, |W_ij| ≥ 3: M_ij = 0;
- |W_ij| = 2: M_ij = G(W_ij)·π(X\(A_i∪B_j));
- W_ij = {w} (then w ∉ U): M_ij = Σ_{z∈A_i−w} G(w,z)·π(X\((A_i\{w,z})∪B_j));
- M_ii = G(T_i)·π(R_i).

Conversely every pair (G, V₀) with G alternating and G·V₀ = 0 arises.

*Proof.*
1. W_ij = ∅ is invalid (∅ ∈ ↓𝒯), so W ≠ ∅. A term Q of (G3) with (A_i\Q)∩B_j ≠ ∅ has a repeated
   column, so Q ⊇ W. Hence no term if |W| ≥ 3, Q = W if |W| = 2, Q = {w,z} if W = {w}.
2. For such Q, |(A_i\Q)∪B_j| = a−2+b = n.
3. The row space of φ is V₀^⊥, so the maximal minors of φ are, up to one constant, the
   complementary Plücker coordinates of V₀: det φ(Z) = c·π(X\Z) (no signs in characteristic 2).
4. Diagonal: Q = T_i, and Y_i = X\R_i.
5. Converse: G descends to F on k^X/V₀ ≅ k^n, as in G's Lemma 1 step 4. ∎

- For U = X there are no singleton or empty labels, so only the pair formula occurs: this is
  G's Lemma 1 with v replaced by π.
- Self-check: e = 1 gives π(r) = v(r), which is exactly G's Lemma 1.

## 2. Regime α: K ⊇ U, outside points non-U

### 2.1 Entries of N_K [proved by hand]

Let K ⊇ U be an n-set, O = X\K. All T-pairs lie in K, so F = Σ_{P∈𝒯} g_P e_P^*.

1. **Vanishing.** If i ≠ j and W = A_i∩B_j ⊆ K, then N_ij = 0.
   - Terms with Q ⊆ K need Q ∈ 𝒯 with Q ⊇ W, so W ∈ ↓𝒯, which is invalid.
   - A term Q = {z,v} with z ∈ O needs W ⊆ {v}. Then W = {v} with v ∉ U (validity), and
     F(p_z, e_v) = Σ_{u: uv∈𝒯} g_{uv} p_z(u) = 0 because v has no T-neighbour.
   - Q ⊆ O forces W = ∅.

   So N_ij ≠ 0 (i ≠ j) needs W∩O ≠ ∅, that is S_i∩C_j∩O ≠ ∅ (O ∩ U = ∅). This is the arc set of
   D_K (C §8).
2. **Cycles.** A vertex on a cycle has an out-arc and an in-arc, so S_i∩O ≠ ∅ ≠ C_i∩O. Let J be the
   set of such items. Then det N_K = Π_{i∉J} N_ii · det N_K[J] (every permutation fixes I\J). Two
   items with the same type (σ, γ) = (S∩O, C∩O) are never joined by an arc (σ ∩ γ = ∅), so the
   diagonal blocks of N_K[J] by type are diagonal.
3. **Diagonal.** N_ii = g_{T_i}·det P[O∩Y_i, R_i∩K] ≢ 0, where P is the matrix of the p_z. So
   N_ii ≢ 0.

### 2.2 c-vector and fold form [proved by hand]

- c_i := ι_F φ(A_i) ∈ Λ^{a−2}(k^K). Writing φ(A_i) = e_{A_i∩K} ∧ ∧_{z∈S_i∩O} p_z and expanding,
  > c_i(S′) = Σ_{P∈𝒯, P∩S′=∅, A_i∩K ⊆ S′∪P} g_P · det P[S_i∩O, (S′∪P)\A_i].
- N_ij = Σ_{S′} c_i(S′)·det P[C_j∩O, (K\S′)\B_j].
- Equivalently, each monomial of N_ij is a "fold" of (A_i, B_j) onto a restricted pair (A′,B′) on K
  with A′∩B′ = P ∈ 𝒯 and A′∪B′ = K. The outside A-points of A_i go to A′\A_i, the outside B-points
  of B_j go to B′\B_j, and the monomial is g_P·Π p_z(image).
- Self-check: distinct P give distinct g-monomials, and each minor is a nonzero polynomial. So
  c_i(S′) ≢ 0 iff such a P exists.

### 2.3 Theorem J3 (Criterion τ) [proved by hand]

*Statement.* Regime α. For each j choose τ_j ⊆ K\A_j with |τ_j| = |S_j∩O|, and put
S′_j = (S_j∩K) ∪ τ_j. Define bad(i,j) (i ≠ j) ⇔ some P ∈ 𝒯 has P∩S′_j = ∅ and A_i∩K ⊆ S′_j∪P. If
bad is acyclic, then the c_i are linearly independent, so m ≤ f. The same holds on the B-side
(A ↔ B, S ↔ C).

*Proof.*
1. *Diagonal.* By §2.2, the coefficient of e_{S′_j} in c_j needs T_j ⊆ S′_j ∪ P. Since
   T_j ∩ S′_j = ∅ (τ_j avoids A_j), this forces P = T_j. The coefficient is then
   g_{T_j}·det P[S_j∩O, τ_j] ≢ 0.
2. *Off the diagonal* the coefficient is 0 unless bad(i,j).
3. An acyclic order makes the matrix [c_i(S′_j)] triangular, so the c_i are independent.
4. They lie in Im ι_F, so m ≤ rank ι_F ≤ g(n,a−2) = f (Lemma R via (G3)).
5. *B-side.* rank(ι_F on Λ^b) = rank(F∧ on Λ^{b−2}V*) = rank(ι_F on Λ^{n−b+2} = Λ^a) by the Hodge
   isomorphism. So the bound is the same f. ∎

*Remarks.* With S′_j = S_j for inside items, bad(i,j) between two inside items is exactly the
negation of (P1), so the inside items form an antichain. All bad arcs pass through items with
outside A-points.

*Computed* (`crit_tau.py`, literal re-check of the triangular coefficient matrix from c_i on every
certificate): **26/47** regime-α cores, including survivors `s102_12` and `s300_15`.

## 3. Excess 2 in regime α

Here O = {x,y}. The J-items are of two types:
- xy: x ∈ S_i, y ∈ C_i;
- yx: y ∈ S_i, x ∈ C_i.

Write a_i = A_i∩K and b_i = B_i∩K. Then |a_i| = a−1, |b_i| = b−1, a_i∩b_i = T_i, and R_i ⊆ K has
2 points. Put q_z = G p_z, where G is the alternating matrix of F on K.

### 3.1 Theorem J5 (reduction to the split block) [proved by hand]

*Statement.* det N_K = Π_{i∉J} g_{T_i}π(R_i) · Δ, with Δ = det [[D₁, X],[Y, D₂]], where:
- D₁, D₂ are diagonal, with d_i = g_{T_i}·(p_x∧p_y)(R_i);
- for i ∈ xy, j ∈ yx: X_ij = [ι_{q_x}(e_{a_i}) ∧ e_{b_j} ∧ p_x]. Explicitly:
  - 0 if |a_i∩b_j| ≥ 2;
  - q_x(w)·p_x(r) if a_i∩b_j = {w} and K\(a_i∪b_j) = {r} (pair arc);
  - Σ_{P∈𝒯, |P∩a_i|=1} g_P p_x(P₁)p_x(P₂) if a_i ⊔ b_j = K (singleton arc W = {x});
- Y_ji is the same with (x, yx, xy) and y exchanged.

*Proof.*
1. §2.1 gives the factorisation, and the vanishing of same-type entries (W ⊆ K).
2. For i ∈ xy, c_i = ι_F(e_{a_i} ∧ p_x) = ι_F(e_{a_i}) ∧ p_x + ι_{q_x}(e_{a_i}). This is the
   derivation rule of ι_F = Σ g_P ∂_u∂_w in characteristic 2, with the mixed term
   Σ_P g_P(p(u)∂_w + p(w)∂_u) = ι_{Gp}.
3. *Cross entries.* For j ∈ yx, φ(B_j) = e_{b_j} ∧ p_x, and the first term wedges p_x twice. What
   is left is X_ij = [ι_{q_x}e_{a_i} ∧ e_{b_j} ∧ p_x].
   - A term u needs (a_i−u)∩b_j = ∅.
   - If a_i∩b_j = {w}, only u = w survives and p_x is evaluated at the missing point r.
   - If a_i ⊔ b_j = K, every u survives with r = u, giving Σ_{u∈a_i} q_x(u)p_x(u). Pairs inside
     a_i appear twice and cancel.
4. *Diagonal.* The ι_{q_x} term dies, because (a_i−u)∩b_i ⊇ T_i−u ≠ ∅. In the ι_F term only
   P = T_i survives. ∎

*Computed:* every block of every family below was checked entry by entry against the literal
meet matrix (`osit.py formula_check`): 0 mismatches.

*Observation (the split block needs no validity).* Δ is defined by the K-configuration alone.
- In `absblock.py`, random configurations *without any validity* gave det Δ ≠ 0 in 4 446 / 4 446
  blocks up to size 147 at (5,5), where rank ι_F ≤ 48.
- So Δ is not a rank-bounded object. The content of validity in regime α, e = 2, is only that the
  same-type entries vanish (D₁, D₂ diagonal).
- **But Δ can vanish** (§4).

### 3.2 Which pairs interact

- Within the class xy, the pairs (a_i, b_{i′}) form a valid (a−1, b−1)-family on K w.r.t. ↓𝒯. This
  is P6's class structure, with the non-T pair {x, y} in split position.
- Cross-class pairs are always valid (W ∋ x or y).

### 3.3 Theorem J4 (support certificates) [proved by hand]

*Statement.* Regime α, e = 2. Suppose every SCC block C of D_K (C ⊆ J) has, for some z ∈ {x,y}, a
set Σ ⊆ K such that:
- (i) Σ ∩ R_i ≠ ∅ for every i ∈ C;
- (ii) every monomial (§3.1, with g restricted to 𝒯_C = {T_l : l ∈ C}) of every z-arc inside C has
  a p-point outside Σ.

Then det N_K ≢ 0, so m ≤ f.

- *(tri)* (ii) may be weakened to: the arcs of C that keep a monomial inside Σ, together with the
  other point's arcs, form an acyclic digraph.
- *(two-sided)* p_x is supported on Σ_x and p_y on Σ_y. Then (i) becomes "R_i = {r,s} with r ∈ Σ_x,
  s ∈ Σ_y or the reverse", and the alive arcs must be acyclic.

*Proof.*
1. det N_K = Π_C det N_K[C] over the strong components of the support (each permutation's cycles
   lie in components). Each factor is a separate polynomial and may be evaluated at its own point.
2. *The special point for C:* g_P = 0 for P ∉ 𝒯_C, and generic on 𝒯_C; p_z generic on Σ and 0 off
   Σ; the other vector generic.
3. *Diagonal:* g_{T_i} ≠ 0, and (p_x∧p_y)(R_i) ≠ 0 by (i).
4. *z-arcs:* each monomial contains p_z at both of its points, so by (ii) every z-arc entry is 0.
5. *Remaining arcs* carry the other point z′. They all go from the class with z′ ∈ S to the class
   with z′ ∈ C, so they form an acyclic digraph.
6. The block is triangular with nonzero diagonal. ∎

The (tri) and two-sided versions are the same argument. The hypothesis is finite and
combinatorial (the monomial point sets are explicit).

**Computed** (`osit.py`, `osit2.py` with CP-SAT; every two-sided solution is re-checked on the
literal meet matrix at the special point: triangular, nonzero diagonal, det ≠ 0).

| blocks (regime α, e = 2, cyclic SCCs) | one-sided | + tri | + two-sided | uncertified |
|---|---|---|---|---|
| all 47 cores' blocks (21, incl. survivors) | 21 | — | — | 0 |
| random families (`genalpha.py`, 27 087 families with a cyclic K) | 95 842 | 1 511 | 767 | **77** (47 families) |

- The 77 uncertified blocks still have det ≠ 0 at a random point. In 23 of the affected families
  another K ⊇ U is fully certified.
- **The survivors** (`e2e_survivors.py`, `logs/e2e_survivors.out`), all with K = U, z = 8:

  | survivor | block | Σ |
  |---|---|---|
  | `s102_12` | {19,20} | {0,2} |
  | `s300_11` | {20,21} | {2,4} |
  | `s300_15` | {19,20,21} | {1,6} |

  - Each block is literally triangular with nonzero diagonal at the special point.
  - The generic det N_U ≠ 0.
  - So H's three survivors have **proved** certificates (Theorem J4). They no longer depend on
    the Proposition E solver.
- *Relation to Q♯.* J4 is the regime-α analogue of Q♯'s step 5. Q♯ makes q vanish on Z_x, so that
  the pivot block becomes diagonal. J4 makes p_z vanish off Σ, so that the z-arcs disappear.

## 4. Conjecture α, its refutation, and Lemma N1⁺

**Conjecture α** (formulated from the data): in regime α, det N_K ≢ 0 for every n-set K ⊇ U.

**Evidence that looked strong** [computed]:
- every K ⊇ U of all 47 regime-α cores;
- 170 028 random regime-α families (`genalpha.py`, (4,4,e=2), (4,5,3), (5,5,2), (5,5,3), (5,6,2),
  (6,6,2), SCCs up to 26 items), with 0 failures;
- control (`control.py`): families made invalid by weak-valid items fail for some K ⊇ U in 11/1 805
  and 31/2 701 cases. So validity was doing real work.

**Refutation** [computed, exact data]. The abstract split-block search with within-class validity
(`absblock.py 4 6 … 1`) found three zero blocks. Lifted to families on K ∪ {8, 9}
(`abs_lift.py`, output in `logs/abs_4_6_lift.out`):
- type (4,6), n = 8, m = 9, |U| = 8, 𝒯 a perfect matching of U;
- literally valid (referee checker);
- det N_U = 0 in 4/4 independent random draws, where K = U is forced;
- generic Lemma N holds (3/3);
- one of them: {(0258|124569), (1238|013459), (2458|012569), (1258|023459), (4568|012469),
  (0279|035678), (1379|012368), (1369|123578), (0379|012678)} (A|B, points as digits).

So Lemma N1 with K ⊇ U is **not** universal in regime α, even at e = 2. These families are covered at
the bound level by Theorem 4 (a = 4).

**Lemma N1⁺ (free pairs)** [proved by hand: the same vanishing argument]. In regime α, F may also
carry any pair Q ⊆ K that is not a label A_i∩B_j ⊆ K and contains no singleton label in K. Off-diagonal
entries with W ⊆ K still vanish, and the diagonal is unchanged (Q ⊇ T_i forces Q = T_i). With this
support all three (4,6) families have det ≠ 0 (`n1plus.py`). This is the regime-α analogue of Q♯⁺.
A "saturated" version (no free pairs) would be the analogue of Hole 1.

**Abstract split-block search** (`absblock.py`, 150 s per row, within-class validity, zero = two
independent random draws both 0):

| (a,b) | 𝒯 on K | blocks | det Δ = 0 |
|---|---|---|---|
| (4,4) | random | 469 917 | 0 |
| (4,5) | perfect matching | 411 927 | 0 |
| (4,6) | random | 347 536 | 10 |
| (4,6) | perfect matching | 336 945 | 145 |
| (5,5) | perfect matching | 295 096 | 0 |
| (5,6) | random | 257 213 | 0 |
| (5,6) | perfect matching | 244 837 | **2** |
| (5,7) | perfect matching | 215 683 | 0 |
| (6,6) | random / perfect matching | 184 631 / 195 105 | 0 / 0 |
| (6,7) | random | 132 939 | 0 |

- Without any validity, 0 zeros in 45 270 / 16 745 / 12 978 / 11 593 / 10 919 blocks at
  (4,4)/(4,6)/(5,6)/(6,6)/(6,7). Zeros need within-class validity, and in every zero 𝒯 is a perfect
  matching of the T-points.
- **a ≥ 5 is affected too.** The two (5,6) zeros lift to valid families (m = 11, 15; |U| = 8, n = 9,
  K = U ∪ {3}) with det N_K = 0 in 4/4 draws and generic Lemma N true (`logs/abspm_5_6_lift.out`).
  Theorem 4 does not cover these, but they have m ≪ f = 75.
- **Lemma N1⁺ certifies every lifted zero**: both (5,6) families, the three printed (4,6) random-𝒯
  ones and the three printed (4,6) PM ones (`logs/abspm_5_6_n1plus.out`, `logs/abspm_4_6_n1plus.out`).

## 5. Regime β (|U| > n)

`n1beta.py` (all n-sets K, all 201 regime-β cores):
- some K has det N_K ≠ 0 in every core;
- 199 cores have an acyclic O′ K (the other two are closed by MD_2, H §5);
- among K satisfying O′(a), N1 fails in 77 cases, **all with every outside point a T-point**;
- K with a non-U outside point never failed on cores.

The "mixed conjecture" (any O′(a) K with a non-U outside point works) is **false**:
`genmix.py` found 1 125 random families with a failing mixed K (1 038 at (4,5,3), 76 at (5,5,3),
5 at (4,4,2), 5 at (5,5,2), 1 at (5,6,2)), out of 73 401 (`logs/gm_*`, items saved for failures).

For U = X, e = 2 cores:
- N1 never failed when the two outside points lie in different T-components of size ≥ 3
  (309 cases);
- the failures (9 of about 3 100 K) are T-edges in K₂ components, i.e. perfect-matching-like
  positions, and 3 others.

With Lemma J1 this is the natural setting for a two-pivot Q♯; that theorem was not proved.

## 6. What is proved, and the sharpest open statements

**Proved (classes)**, all at det level, with no induction hypothesis:
- **(J3)** Criterion τ (any e, regime α);
- **(J4)** support certificates (regime α, e = 2);
- **(J5)** the reduction of regime-α e = 2 to the split block Δ.

Together with H's H1/MD_k/P6 and the refereed O/O′, **all 245 distinct excess cores in the data
closes by a proved criterion.** H's three survivors close by J4.

**Open, sharpest:**
1. **Regime α, e = 2**: det Δ ≢ 0 is false in general (the (4,6) PM examples). The open statement is
   the free-pair version: *for 𝒯 ⊆ K and K ⊇ U, the matrix of Lemma N1⁺ is nonsingular*, or, failing
   that, a saturated-PM exception like Hole 1.
   - Without free pairs it fails already at (5,6) (§4). With free pairs no failure is known, but N1⁺
     was only run on the lifted zeros, not on a random battery.
2. **Regime β** (|U| ≥ n+1: 201 of 248 cores, including all U = X excess cores): no general argument.
   Lemma J1 gives the U = X formula M_ij = G(W)·π(R); the observed N1 failures are
   perfect-matching-type positions of the outside T-points.
3. Hole 2 therefore splits like Hole 1: a generic part where support/pivot specialisations work,
   and a perfect-matching residue.

**On the four ideas of the brief.**
- (1) The multi-kernel is π (Lemma J1). In regime α the pivot becomes a support choice for p_z
  (J4). It covers 99.9% of blocks, but not all.
- (2) Folding an outside point onto a non-U point of K that it never meets is a merge, and the
  specialisation of N_K is the merged family's N_K. Cores are merge-free, so this gives nothing at
  core level. No exact e → e−1 recursion was found. Instead, e = 2 reduces to the validity-free
  block Δ (J5).
- (3) J3/J4 are explicit Lemma-N certificates of full rank d = n (= 2(a−1) when a = b), matching
  the d = 8 that H saw.
- (4) The residue is identified for regime α, e = 2 as the blocks where every support choice
  fails: 77 of 98 197, plus the (4,6) PM zeros of Δ itself. It is not identified for regime β.

## Files (`compute/calbet/j/`)

- `jlib.py`: loaders (all excess cores), N_K construction, SCCs.
- `stats.py`: shape statistics and N1 for all K ⊇ U (`logs/stats.jsonl`).
- `crit_tau.py`: Theorem J3 with literal c-vector re-check (`logs/crit_tau_cores.jsonl`).
- `classw.py`: exact class supports and class weights (refined O3; `logs/classw_cores.jsonl`).
- `osit.py`, `osit2.py`: Theorem J5 formulas and their check; Theorem J4 one-sided / tri /
  two-sided (`logs/osit*.jsonl`).
- `e2e_survivors.py`: survivors end to end (`logs/e2e_survivors.out`).
- `genalpha.py`, `control.py`, `genmix.py`: random regime-α, invalid control and mixed-K families
  (`logs/ga_*`, `logs/gm_*`).
- `absblock.py`, `abs_lift.py`, `n1plus.py`: the abstract split block, lifting zeros to families,
  Lemma N1⁺ (`logs/abs_*`).
- `n1beta.py`: regime β, all K (`logs/n1beta.jsonl`).
