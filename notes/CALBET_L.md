# Calbet two-families conjecture: Hole 2, regime β (agent L)

Notation as in CALBET_J.md / CALBET_H.md: n = a+b−2, T_i = A_i∩B_i, S_i = A_i∖T_i, C_i = B_i∖T_i,
Y_i = A_i∪B_i, R_i = X∖Y_i, 𝒯 = {T_k}, U = ∪𝒯, e = |X|−n. For an n-set K ⊆ X, O = X∖K, and
**N_K** is the fixed-base (Lemma N1) specialisation: φ = [I | P] (identity on K, φ(z) = p_z for
z ∈ O), F = Σ_{Q ∈ 𝒯_K} g_Q e_Q^*. Write G_K for F as a matrix on K, q_z = G_K p_z, and π for the
Plücker vector of ker φ (Lemma J1). A nonzero value of det N_K is a nonzero value of det M, hence
m ≤ f (Theorem R). Code and logs: `compute/calbet/l/` (relative names only). Field: GF(2^16) with
modulus x^16+x^12+x^3+x+1 (new; `llib.py`, whose J1 meet matrix is cross-checked entrywise against
referee-4's literal (G3) code, 16 families / 371 entries, `llib.py` selftest).

Status tags: **[proved by hand]**, **[computed exact]** (an exact nonzero evaluation or exhaustive
check), **[heuristic]**.

## Outcome: **OPEN** — sharpest remaining statement in §6

No counterexample: every family generated — **26 101 distinct adversarial regime-β families**
((5,6) to (6,8), e = 2, 3, U = X, maximal w.r.t. their T-graph, m up to 250) and 157 550 small
perfect-matching families — has det M ≠ 0 at a random point (exact; a proof of m ≤ f for each).
What is new:

1. **Lemma L0 (isolated-vertex obstruction)** [proved by hand; computed 27 336 / 27 336]. If u ∈ K
   has no T-neighbour in K and u lies in more T-sets than R-sets (t_u > r_u), then det N_K ≡ 0.
   This explains most regime-β failures of fixed bases (J §5, the refuted "mixed" guess): the
   failing K have a radical point of F, not a "perfect-matching position" as such. For 𝒯 a
   perfect matching and e = 2, the only iso-free bases are the **pair-outs** K = X∖P, P ∈ 𝒯.
2. **Lemma L1 (factorisation, any e, any regime)** [proved by hand]: det N_K =
   Π_{i∉J_K} g_{T_i}π(R_i) · det N_K[J_K], J_K = {i : A_i∩O ≠ ∅ ≠ B_i∩O}. For a perfect matching and
   a pair-out, J = Π_P ∪ α_P ∪ β_P is exactly the **P6-shaped** part (Proposition L3).
3. **Theorem L2 (multi-pivot kill = Q♯ for e ≥ 2)** [proved by hand], with a block (SCC) form.
4. **Theorem L3 (PM pair-out certificate, purely combinatorial)** [proved by hand; sound
   1 146 / 1 146; certifies 405 of 538 perfect-matching e = 2 battery families].
5. **Lemma L4 (T-merge): an e → e−1 reduction that works when U = X** [proved by hand; computed]. Two T-points
   that never share a Y_i, and avoid two forbidden label patterns, can be identified; the merged
   family is valid of the same type and size with excess e−1, at det level and at bound level.
   Iterated down to e = 1 it closes **72 of the 245 distinct cores** outright via the refereed
   Corollary O1 / Theorem Q♯ (unconditional), and 99 battery families.
8. **Round 3** (§8). One shift breaks exactly the P6-split items of {y, t}. Lemma L11 (push the
   A-sets, complete the B-sides freely; only A-side c-vectors matter) repairs the residual T3
   items and closes **243 of the 245 distinct cores** (L9 alone: 102). Theorem L10 (o-items
   lowest order via a restricted F₀ with full-support F₁) has an exact factorisation but
   negligible coverage. On saturated battery families L11 closes 8 / 72.
7. **Round 2** (§7). Theorem L6, P6-det at e = 2 via a "both-null" degeneration, is proved by hand
   and computed exact (15/15); it needs o_P = ∅. Lemma L7 separates the o-items with a restricted
   support, but the combination L6 + L7 is applicable to only 1 of 12 saturated pair-outs. Lemma L8
   shows the soft merge is a det-level *shift*, and Lemma L9 (push-out) is a det-level e → e−1 step
   for every family and a bound-level reduction when the pushed family is valid. **L9 closes
   102 / 245 distinct cores**, including H's three survivors. Item (2) (saturated non-matching
   e = 2) stays open.
6. Coverage of the det-level certificates on the battery and why they stop: in saturated
   families the kill sets Z_z fill K (all 2n labels {z,u} occur), exactly as for Q♯ on perfect
   matchings; §3.3.

Pre-registered headline: **OPEN**, sharpest statement §6.

---

## 1. The fixed-base family in regime β

### 1.1 Lemma L1 (support and factorisation) [proved by hand]

*Statement.* Let K be any n-set and N_K as above (any e, any U). Then N_ij = 0 for i ≠ j unless
W = A_i∩B_j meets O. Every cycle of the support digraph lies in J_K, and

> det N_K = Π_{i∉J_K} g_{T_i}π(R_i) · det N_K[J_K].

Each factor g_{T_i}π(R_i), i ∉ J_K, is a nonzero polynomial. det N_K also factorises over the strong
components of the generic support digraph, and each factor may be specialised separately.

*Proof.*
1. A term of (G3) is Q ⊆ A_i, |Q| = 2, Q ⊇ W. Let W ⊆ K. If Q ⊆ K then G(Q) ≠ 0 needs Q ∈ 𝒯_K, so
   W ∈ ↓𝒯 (W = Q, or W a point of Q ∈ 𝒯, or ∅), which validity forbids.
2. If Q = {z, w} with z ∈ O, then W ⊆ {w}, so W = {w} with w ∉ U (validity). Such w has no
   T-neighbour, so G(z,w) = F(p_z, e_w) = (G_K p_z)_w = 0.
3. Q ⊆ O forces W = ∅. So W ⊆ K gives N_ij = 0.
4. A vertex on a cycle has an out-arc (A_i∩O ≠ ∅) and an in-arc (B_i∩O ≠ ∅), so lies in J_K;
   every permutation fixes I∖J_K pointwise.
5. For i ∉ J_K, T_i ⊆ K (a point of T_i in O would put i in J_K), so N_ii = g_{T_i}π(R_i), and
   π(R_i) is a maximal minor of the generic N×e matrix [I_O; P] restricted to R_i. ∎
6. The SCC statement is G's strong-component refinement (CALBET_G §3).

This is J §2.1 without "regime α"; for e = 1 it is G's Lemma 2.

### 1.2 Lemma L0 (isolated-vertex obstruction) [proved by hand]

*Statement.* Let u ∈ K have no T-neighbour in K. Then in N_K every entry with u ∈ A_i∩B_j vanishes
(including N_ii when u ∈ T_i). Hence if t_u > r_u, where t_u = #{i : u ∈ T_i} and
r_u = #{i : u ∈ R_i}, then det N_K ≡ 0.

*Proof.*
1. F's support is 𝒯_K and no pair of it contains u, so F(e_u, ·) = 0. As φ(e_u) = e_u,
   G(u, w) = F(e_u, φe_w) = 0 for every w ∈ X.
2. If u ∈ W_ij, every term Q ⊇ W contains u, so has G(Q) = 0.
3. So N[𝒜, ℬ] = 0 with 𝒜 = {i : u ∈ A_i}, ℬ = {j : u ∈ B_j}. If |𝒜| + |ℬ| > m the matrix has no
   nonzero diagonal (Frobenius–König).
4. |𝒜| + |ℬ| = (s_u + t_u) + (c_u + t_u) = m − r_u + t_u. ∎

*Definition.* K is **iso-free** if no U-point of K has all its T-neighbours in O = X∖K (non-U
points of K are ignored; they have t_u = 0).

*Remarks.*
- For e = 1 and a perfect matching, K = X − x isolates the partner x̄; L0 applies as soon as
  #{T_i = {x, x̄}} > #{R_i = {x̄}}. This is the Q♯ obstruction in its crudest form.
- With e = 2 and 𝒯 a perfect matching of X, O = {x, y} is iso-free iff {x, y} ∈ 𝒯 (otherwise x̄ and
  ȳ are isolated). So the "failures at perfect-matching positions" are Lemma L0.
- With e = 3 and a perfect matching there is no iso-free base at all, but r_u ≈ 3m/N exceeds
  t_u ≈ 2m/N, and many bases still work (bat_5_6_3_pm: every family has ≥ 6 working K).
- Non-U points of K are isolated but have t_u = 0, so they never trigger L0.

*Computed* (`lemmaL0.py`, `bat_5_6_2_random` + `bat_5_6_3_pm`, every n-set K):

| class of K | det N_K ≠ 0 | det N_K = 0 |
|---|---|---|
| some isolated u with t_u > r_u (L0 predicts 0) | **0** | 27 336 |
| isolated u, but t_u ≤ r_u for all of them | 1 194 | 7 279 |
| iso-free | 5 382 | 224 |

So L0 accounts for 27 336 of the 34 839 zero bases in this sample. The other zeros (isolated u with
t_u ≤ r_u, and 4% of iso-free bases) are not explained by a single radical point.

*On the 201 regime-β cores of H and J* (`cores_beta.py`, `logs/cores_beta.out`; 126 with U = X,
75 with U ≠ X): **every core has an iso-free K with det N_K ≠ 0**. Iso-free bases work in
4 371 of 4 448 cases, bases with an isolated U-point in 640 of 5 837. Pair-outs of K₂ components
fail in 59 of 160 cases, **all in families whose T-graph is not a perfect matching of U**
(6 / 46 with U = X, 53 / 109 with U ≠ X); in the 5 perfect-matching cases all pair-outs work.

## 2. Perfect matchings, e = 2: the pair-out is the P6-shaped subfamily

### 2.1 Proposition L3 [proved by hand]

Let U = X, |X| = n+2, 𝒯 a perfect matching of X, P = {x, y} ∈ 𝒯, K = X∖P. Then
J_K = Π ∪ α ∪ β with Π = {T_i = P}, α = {x ∈ S_i, y ∈ C_i}, β = {x ∈ C_i, y ∈ S_i} — the classes of
Theorem P6. So

> det N_{X∖P}(𝓕) = Π_{i ∈ o_P} g_{T_i}π(R_i) · det N_{X∖P}(𝓕_P),  𝓕_P := Π ∪ α ∪ β,

and 𝓕_P is a valid family satisfying P6's hypothesis (o_P = ∅). Inside 𝓕_P:
- x-arcs (label {x,u}): Π→β, α→Π, α→β; y-arcs: Π→α, β→Π, β→α; no arc inside Π, α or β, and
  no {x,y}-labelled arc;
- with q_x(u) = g_{Q(u)}p_x(ū), q_y(u) = g_{Q(u)}p_y(ū), Λ = p_x∧p_y, γ = Σ_Q g_QΛ(Q):
  Π-diagonal γΛ(R_i); α, β-diagonal g_{T_i}Λ(R_i); x-arcs q_x(u)Λ(R) except α→β, which is
  q_x(u)p_x(s) (R = {y,s}); y-arcs symmetric, β→α being q_y(u)p_y(s).

*Proof.* x ∈ T_i forces T_i = P (matching). Otherwise one of x, y must be in S_i and the other in
C_i. The arc list is Lemma D1's case analysis: an α→α arc would need x ∈ B_j or y ∈ A_i; a Π→Π
label has ≥ 3 points by validity; an {x,y} label needs x, y ∈ A_i ∩ B_j, i.e. Π→Π. The entries are
Lemma J1 with π({x,y}) = 1, π({x,s}) = p_y(s), π({y,s}) = p_x(s), π(R) = Λ(R) for R ⊆ K. ∎

So for perfect matchings with e = 2, Hole 2 is the statement "det N_{X∖P}(𝓕_P) ≢ 0" for
P6-shaped families: it never sees the o-items. (Theorem P6 bounds |𝓕_P| itself, but the
determinant of 𝓕's matrix needs the det-level statement.)

### 2.2 Theorem L3 (pair-out kill) [proved by hand]

*Statement.* In the setting of L3, let z ∈ P, z′ the other point, Z_z = {u ∈ K : {z,u} = A_i∩B_j
for an arc inside J}, and Z̄_z its set of partners. If R_i ⊄ Z̄_z for every i ∈ J, then
det N_{X∖P} ≢ 0, so m ≤ f.

*Proof.* Take g and p_{z′} generic, p_z generic on K∖Z̄_z and 0 on Z̄_z. Then
q_z(u) = g_{Q(u)}p_z(ū) = 0 for u ∈ Z_z, so every z-arc vanishes. The z′-arcs alone are acyclic
(for z = y: α→Π→β and α→β, order α < Π < β). Diagonals: Λ(r,s) = p_x(r)p_y(s) + p_x(s)p_y(r) ≢ 0 as
soon as one of r, s carries a free p_z-coordinate, i.e. R_i ⊄ Z̄_z; and γ ≢ 0 because Z̄_z ≠ K (some
R_i ⊄ Z̄_z). With Lemma L1 the determinant is a nonzero product. ∎

*Computed* (`l3check.py`, `logs/l3check.out`; perfect-matching e = 2 families of
bat_6_6_2_pm, bat_6_8_2_pm, bat_6_6_2_random, b2_6_6_2_pm, b2_5_7_2_pm): whenever the
hypothesis holds the J-block is literally triangular with nonzero diagonal (**1 146 / 1 146**).
Families certified: 405 of 538. It fails on saturated families: there Z_x = Z_y = K
(`pmpair.py`; in 8 of the 11 (6,8) PM families every pair-out has |Z_x| = |Z_y| = 12 = n,
and L3 certifies 1 of the 11).

## 3. Theorem L2: multi-pivot kill (Q♯ for e ≥ 2)

### 3.1 Statement and proof [proved by hand]

Fix an n-set K, a strong component C (|C| ≥ 2) of the generic support digraph of N_K, and a
*kill set* κ ⊆ O × K. Call an arc of C *killed* if its label is {z,u} with (z,u) ∈ κ, and suppose
the non-killed arcs of C (labels {z,u} ∉ κ, singleton labels {z}, labels inside O) form an acyclic
digraph. Take g generic on 𝒯_K and p_z a generic vector of null(G_K[κ_z, ·]) for each z ∈ O
(κ_z = {u : (z,u) ∈ κ}). If every diagonal entry of N_K[C] is nonzero at this point, then
det N_K[C] ≢ 0. If this holds for every component (and singleton components have generically
nonzero diagonal), det N_K ≢ 0 and m ≤ f.

*Proof.* q_z = G_K p_z vanishes on κ_z, so G(z,u) = 0 and every killed entry G(z,u)π(R) is 0. The
remaining support is acyclic, so N_K[C] is triangular at the point and its determinant is the
product of the diagonal. The global statement is Lemma L1's SCC factorisation. ∎

- For e = 1, κ = {x} × Z_x and C ⊆ I_x, this is Theorem Q♯ (Lemma 3 becomes "q_x ∈ Im G_K, zero
  on Z_x").
- For e = 2, killing *all* y-labels leaves cycles only inside {x ∈ T_i}, where Q♯(x)'s Z_x
  suffices; and {x,y}-labelled arcs are always acyclic (a vertex on a cycle of them has x, y in
  A and in B, so T = {x,y}, and Π→Π arcs do not exist).
- If 𝒯_K has a perfect matching, G_K is invertible and q_z can be any vector vanishing on κ_z; the
  diagonal conditions on q are then automatic (labels are never T-pairs), and only the π- and
  G(z,z′)-conditions remain. These are Pfaffian/matching conditions on 𝒯_K.

### 3.2 Coverage [computed exact; `cert2p.py`, `run_bk.py`, `battery3.py`]

Every certificate was verified literally: the block is triangular at the special point and its
determinant is nonzero (asserted in code).

| battery | families | certified by L2 (some K) |
|---|---|---|
| (5,6,2), random 𝒯 | 292 | 284 |
| (5,6,2), matching + one P₃ | 243 | 216 |
| (5,7,2), matching + one edge | 106 | 105 |
| (6,6,2), random 𝒯 | 59 | 57 |
| (6,6,2), perfect matching | 51 | 39 |
| `battery3` (5,6,2), matching + 2 edges, anti-L2 | 1 165 | 1 130 |
| `battery3` (5,7,2), random 𝒯, anti-L2 | 545 | 493 |
| `battery3` (6,6,2), matching + 1 edge (4-vertex component), anti-L2 | 579 | **202** |

### 3.3 Why the kill certificates stop [computed]

- In every L2 failure inspected (14 families, `diag_bk.py`, `diag3.py`) the hard block contains
  almost every possible pivot label: 17–20 of the 2n = 20 labels {z,u} at (6,6), 12–18 of 18 at
  (5,6), with |Z_z| = n for both pivots in the perfect-matching cases. For an invertible G_K,
  |Z_z| = n forces p_z = 0 and kills the diagonal.
- It happens already at m ≈ 25–35 for (5,6) when 𝒯 has a 5-vertex component and K₂'s
  (`battery3` finds such families within seconds). So L2 is **not** a proof of the non-PM case:
  the analogue of Q♯'s non-cut-vertex argument fails because the split items (x ∈ S, y ∈ C)
  carry labels {x,u}, {y,u} with u anywhere in K, and Lemma 3's freedom is spent.
- This is the same saturation mechanism as Hole 1 (CALBET_G §4), now without the perfect
  matching: in regime β, "saturated" (all 2n pivot labels present) rather than "perfect matching"
  is the obstruction for triangular certificates.

## 4. Lemma L4 (T-merge): a reduction from e to e−1

*Statement* [proved by hand]. Let 𝓕 be valid and y ≠ y′ ∈ X with
- (i) no Y_i contains both y and y′;
- (ii) no off-diagonal label A_i∩B_j equals {y, t} with {y′, t} ∈ 𝒯, or {y′, t} with {y, t} ∈ 𝒯;
  and no label equals {y} when y′ ∈ U, or {y′} when y ∈ U.

Let 𝓕′ be 𝓕 with y′ renamed y. Then 𝓕′ is a valid family of the same type and size on X − y′
(excess e − 1), and det M(𝓕) specialises to det M(𝓕′) (φ(y′) = φ(y)). Hence det-level Lemma N or
the bound for 𝓕′ gives it for 𝓕.

*Proof.*
1. By (i), renaming is injective on every A_i, B_i, so sizes and |T′_i| = 2 are kept.
2. Labels. If y ∈ A_i, y′ ∈ B_j (or the reverse), then y ∉ B_j and y′ ∉ A_i by (i), so
   W′ = W ∪ {ȳ} with W ∌ y, y′.
   - W′ ⊆ T′_k = {ȳ, t} would need W ⊆ {t}.
   - W = ∅ is invalid in 𝓕.
   - W = {t} needs t ∉ U, but t ∈ T_k ⊆ U.
   So W′ is never in ↓𝒯′.
3. Otherwise W′ is the image of W. Image(W) ⊆ image(T_k) with W ⊄ T_k needs W ∋ y, T_k ∋ y′ and
   W − y ⊆ T_k − y′, or the reverse: W ∈ {{y}, {y,t}} with T_k = {y′,t}. These are excluded by
   (ii); a singleton {y} with y′ ∉ U stays outside U′.
4. If two items coincided after renaming, then A′_i∩B′_j = T′_i, contradicting 2–3, so m is kept.
5. *Det level.* φ = φ′∘ψ with ψ the renaming, which is injective on each A_i, B_j, gives
   φ(A_i) = φ′(ψA_i) and φ(B_j) = φ′(ψB_j), so M(𝓕)(φ′ψ, F) = M(𝓕′)(φ′, F) entrywise (CALBET_C
   §4, "folds"). ∎

*Remarks.*
- For y, y′ ∉ U this is the classical merge (G1); (ii) is then vacuous.
- Merging two T-points with different partners creates a T-vertex of degree 2, so after a merge
  the T-graph is not a perfect matching unless y, y′ had a common partner (P₃ → K₂).
- H's cores are merge-free only for non-U points, so L4 is a genuinely new reduction on them.

**Computed** (`tmerge.py`, `tmerge_chain.py`; every merged family re-checked literally valid;
depth-first over merge choices down to e = 1, then classified by the refereed e ≤ 1 results).

| set | distinct | T-mergeable | closed: e=1 & U≠X (O1) | closed: e=1, U=X, non-PM (Q♯) | → Hole 1 (PM) | stuck |
|---|---|---|---|---|---|---|
| H's stored excess cores | 171 | 10 | 3 | 6 | 0 | 162 |
| H's generated cores, run 1 | 44 | 40 | 15 | 25 | 0 | 4 |
| H's generated cores, run 2 | 30 | 24 | 7 | 16 | 1 | 6 |
| survivors | 3 | 0 | — | — | — | 3 |
| battery (7 files) | 1 891 | 233 | 0 | 99 | 34 | 1 758 |

So **72 of the 245 distinct cores close unconditionally** by L4 + O1/Q♯ (the 3 survivors are
copies of generated cores that are not T-mergeable). L4 is up-closed-killing: adding items only
adds Y_i's and labels, so saturated families are T-merge-free, and the battery is mostly stuck.

## 5. The battery (task 1)

**Generation** (`gen_l.py`, `battery_l.py`, `battery2.py`, `battery3.py`).
- A T-graph covering X is fixed: perfect matching (plus one P₃ when |X| is odd), matching plus k
  extra edges, or a random edge cover. U = X is enforced by seeding one item per edge.
- All candidate items (T, S, C) are enumerated; a family is grown greedily to **maximality** (no
  item can be added: saturated). Validity is w.r.t. the full edge set, re-checked literally.
- Hill-climbing (drop 1–5 items, regrow to maximal, accept if not worse) with three objectives:
  1. `battery_l`: minimise the number of n-sets K with det N_K ≠ 0;
  2. `battery2`: minimise the number of *iso-free* K with det N_K ≠ 0 (for PM, e = 2: pair-outs);
  3. `battery3`: minimise the number of K certified by Theorem L2 (non-PM T-graphs only).
- Every family reached is evaluated generically (3 draws). An exact nonzero det M is a proof of
  m ≤ f for that family.

**Results** (`stats_l.py`, `logs/stats_*.out`; distinct families; "iso-free all" = every iso-free
K has det N_K ≠ 0 at 3 draws).

| file | type | 𝒯 | fam | m range | max m/f | generic det ≠ 0 | iso-free: all / some / none | T-merge | P6 |
|---|---|---|---|---|---|---|---|---|---|
| bat_5_6_2_pm | (5,6), e=2 | PM+P₃ | 513 | 30–63 | 0.840 | 513 | 513 / 0 / 0 | 76 | 51 |
| bat_5_6_2_random | (5,6), e=2 | random | 735 | 20–63 | 0.840 | 735 | 480 / 255 / 0 | 34 | 26 |
| bat_5_6_3_pm | (5,6), e=3 | PM | 172 | 21–57 | 0.760 | 172 | (no iso-free K) | 105 | 6 |
| bat_5_7_2_pmx1 | (5,7), e=2 | PM+edge | 220 | 47–83 | 0.755 | 220 | 220 / 0 / 0 | 8 | 1 |
| bat_6_6_2_pm | (6,6), e=2 | PM | 97 | 59–134 | 0.807 | 97 | 97 / 0 / 0 | 9 | 3 |
| bat_6_6_2_random | (6,6), e=2 | random | 126 | 48–134 | 0.807 | 126 | 79 / 47 / 0 | 0 | 0 |
| bat_6_6_3_random | (6,6), e=3 | random | 29 | 38–67 | 0.404 | 29 | 17 / 12 / 0 | 1 | 0 |
| bat_6_7_2_pm | (6,7), e=2 | PM+P₃ | 28 | 108–228 | 0.826 | 28 | 28 / 0 / 0 | 1 | 0 |
| bat_6_7_2_random | (6,7), e=2 | random | 39 | 86–159 | 0.576 | 39 | 21 / 18 / 0 | 0 | 0 |
| bat_6_8_2_pm | (6,8), e=2 | PM | 11 | 165–211 | 0.491 | 11 | 11 / 0 / 0 | 0 | 0 |
| **total** | | | **1 970** | | | **1 970** | 1 466 / 332 / 0 | 234 | 87 |

**Second and third objectives** (`summarize_b23.py`, `logs/summary_b23.out`; every family
reached during the climb is kept, deduplicated):

| file | type | 𝒯 | fam | m range | generic det ≠ 0 | some iso-free K fails | **no iso-free K works** |
|---|---|---|---|---|---|---|---|
| b2_5_6_2_pm | (5,6), e=2 | PM+P₃ | 811 | 33–64 | 811 | 0 | 0 |
| b2_5_7_2_pm | (5,7), e=2 | PM | 278 | 50–99 | 278 | 0 | 0 |
| b2_6_6_2_pm | (6,6), e=2 | PM | 127 | 58–150 | 127 | 0 | 0 |
| b2_6_7_2_pmx1 | (6,7), e=2 | PM+P₃+edge | 2 430 | 77–188 | 2 430 | 2 405 | 0 |
| b2_6_8_2_pmx1 | (6,8), e=2 | PM+edge | 5 | 174–250 | 5 | 0 | 0 |
| b2_5_6_3_random | (5,6), e=3 | random | 18 191 | 14–58 | 18 191 | 17 833 | 0 |
| b3_* (anti-L2, three files) | e=2 | non-PM | 2 289 | 20–76 | 2 289 | — | — |

**Small perfect matchings** (`pairout_small.py`, 900 s, maximal and truncated greedy families,
(3,5) … (5,7), e = 2): 157 550 families; some pair-out works in **all**; *every* pair-out works in
all but **5** — four at (4,6) (m = 12–14) and one at **(5,7), m = 38**, all maximal for their
T-graph, with the failing pair-out zero in 10/10 draws and generic det M ≠ 0
(`data/pairout_small_fail.jsonl`). So "every pair-out works" (the analogue of "D′ for every x")
is **false**, exactly as D′-for-every-x fails for small non-saturated a = 4 families.

- **No family with det M ≡ 0 was found**, so there is no headline counterexample. Independent
  check with referee-4's code and field (its own validity test, literal (G3) with n×n minors,
  different modulus) on the largest family of five files, m = 57–134: **5 / 5 valid, det ≠ 0**
  (`logs/xcheck_r4.out`).
- The battery is adversarial for the *fixed-base* certificates, not for the bound: m/f ≤ 0.84.
  Some families are P6- or T-merge-reducible; they are kept because the det-level lemmas must
  hold for them as well.
- `battery_l` drives the number of working bases down to the number of T-pairs for perfect
  matchings and stalls there: every pair-out works, as Lemma L0 and the data say.

## 6. What is proved, and the sharpest open statement

**Proved (this note), all det level:**
- Lemma L1 (factorisation of N_K onto J_K, any e, any U).
- Lemma L0 (isolated radical point with t_u > r_u kills N_K).
- Proposition L3 (perfect matching, e = 2: the pair-out matrix is that of the P6-shaped
  subfamily Π∪α∪β).
- Theorem L2 (multi-pivot kill, block form; contains Q♯ for e = 1).
- Theorem L3 (pair-out kill): **regime β is proved for every valid family with |X| = n+2, U = X,
  𝒯 a perfect matching, and a T-pair P and z ∈ P with R_i ⊄ Z̄_z for every item of Π_P∪α_P∪β_P.**
- Lemma L4 (T-merge) and its corollary: **the bound (and Lemma N) holds for every family that
  reaches excess 1 with U ≠ X, or with U = X and a non-matching T-graph, by T-merges satisfying
  (i)–(ii)**; this covers 72 of the 245 known distinct cores without any other criterion.
- Theorem L6 (round 2): **for P6-shaped families (o_P = ∅) at e = 2, Lemma N reduces to Lemma N
  for the two split families α′, β′ of type (a−1, b−1)**; Lemma L7 (o-separation).
- Lemma L8 (soft merge = shift) and Lemma L9 (push-out): **every family with a valid push-out
  reduces to excess e−1**. With O1/Q♯ this closes 102 of the 245 known distinct cores, including
  the three survivors.
- Lemma L11 (round 3, one-sided push-out with free completion): with O1/Q♯ it closes **243 of the
  245** known distinct cores structurally (bound level). Theorem L10: o-separated both-null
  factorisation.

**Refuted or limited:**
- The kill certificates (Theorems L2, L3) do not cover saturated regime-β families, PM or not:
  L2 fails on 377 of 579 anti-L2 (6,6) families with a 4-vertex T-component (§3.3).
- Fixed bases with an isolated vertex are useless when t_u > r_u (L0); for PM with e = 3 every base
  has one.
- "Every pair-out works" fails ((4,6) and a maximal (5,7), m = 38); the orientation
  (partition-form, Lemma V) specialisation of the pair-out block is nonzero for only 2 of 36
  (family, P) pairs at (6,6) (`l5orient.py`), so the Lemma-V route of Hole 1 does not transfer.

**OPEN, sharpest statement.**

> **Conjecture β (fixed-base form).** Let 𝓕 be valid with |X| ≥ n+2 and |U| > n. Then
> det N_K ≢ 0 for some n-set K; when iso-free n-sets exist, one of them works.
> For e = 2 and 𝒯 a perfect matching this says: some T-pair P has det N_{X∖P}(Π_P∪α_P∪β_P) ≢ 0,
> a statement about P6-shaped families only (Proposition L3).

Evidence [computed]: some iso-free K works in **every** battery family that has one
(1 798 + 21 842) and in all 201 regime-β cores; for perfect matchings with e = 2 some pair-out
works in all 157 550 small families and all 538 battery families. "Every iso-free K" and "every
pair-out" are false (§5). For e = 3 and a perfect matching there is no iso-free K, but some K
works in all 172 families (necessarily outside Lemma L0's range).

The residue is therefore:
1. *e = 2, perfect matching* — the pair-out block of P6-shaped families (Proposition L3). It is the
   excess-2 analogue of Conjecture D′ and has the same structure: diagonal blocks Π, α, β are
   diagonal, and all the content is in the cross arcs x: Π→β, α→Π, α→β and y: Π→α, β→Π, β→α.
2. *saturated non-PM* (all 2n pivot labels present in the hard block) — no triangular certificate
   exists in the fixed-base family; generic det M ≠ 0 always.
3. Cores with neither a valid push-out nor a valid free completion (L9, L11): 2 of the 245 known
   distinct cores (stored #75, a connected non-matching U = X core; generated #26, which reduces
   only to Hole 1), but **64 of 72 sampled saturated battery families**. The sharpest
   reduction-form statement: *every valid family with |X| ≥ n+2 has a point y and an order whose
   pushed A-sets (or B-sets) admit a valid completion on X − y*. This would reduce Hole 2 to Hole 1
   plus the refereed e = 1 cases. It is false-looking on saturated families (no witness found)
   and is a compression statement as strong as the conjecture in general (CALBET_DATA §3).
4. For saturated non-matching e = 2 cores, Theorem L6's factorisation into α′, β′ (smaller valid
   families) holds only after the o-items are separated (L7), and the required both-null form on
   the restricted support usually does not exist (dim S(p) = 0, §7.3).

## 7. Round 2 (coordinator: items (2) and (3))

### 7.1 Why the Q♯ pivot does not lift to e = 2 [proved by hand + computed]

For e = 1, Q♯ pivots at a non-cut vertex x and works because the hard block I_x = {x ∈ T_i} has
only labels {x,u} with u ∉ N(x) (validity), and Lemma 3 lets q be prescribed per component. For
e = 2 with O = {x,y}, the hard block J_K (Lemma L1) also contains the *split* items (x ∈ S, y ∈ C
and the reverse). Their arcs carry labels {x,u}, {y,u} with u anywhere in K. In saturated families
every such label occurs (§3.3), so any kill set must contain all of K for one pivot, which forces
p_z = 0 when G_K is invertible. No choice of base K avoids this: the split items exist for every
O, and they are exactly the P6 split classes of the pair O when O ∈ 𝒯. So the e = 2 analogue of
Q♯ must be an ε-degeneration, not a kill.

### 7.2 Theorem L6 (P6-det at e = 2: "both-null" degeneration) [proved by hand; computed 15/15]

*Statement.* Let |X| = n+2, P = {x,y} ∈ 𝒯, K = X∖P, and suppose o_P = ∅ (every item is in
Π, α or β). Take φ = [I | p_x, p_y] and F(ε) = F₀ + εF₁, with F₀ alternating and
rad F₀ ⊇ W₀ := ⟨p_x, p_y⟩, and F₁ generic. Then the lowest ε-coefficient of det M is, at order |Π|,

> Π_{i∈Π} F₁(p_x,p_y)·Λ(R_i) · det M_{α′}(F₀, W₀) · det M_{β′}(F₀, W₀),

where α′ = {(A−x, B−y) : i ∈ α} and β′ = {(A−y, B−x) : i ∈ β} are the (valid, H §3) split families of
type (a−1, b−1) on K, and M_{α′}(F₀, W₀) is their Lemma-J1 meet matrix on K with kernel W₀
(Λ(R) = (p_x∧p_y)(R) is the Plücker vector of W₀). Since (F₀|_K, W₀) ranges over all J1 data on K,
**Lemma N for α′ and β′ implies Lemma N for 𝓕.**

*Proof.*
1. G₀(x,·) = F₀(p_x, ·) = 0, and likewise for y. So an entry whose label meets P has order ≥ 1,
   and the Π-diagonal G(x,y) = ε p_xᵀF₁p_y has order exactly 1. Labels inside K and the α, β
   diagonals have order 0. π does not depend on ε.
2. Write a_i = A_i∩P and b_j = B_j∩P. An off-diagonal entry can have order 0 only if
   a_i ∩ b_j = ∅. With o = ∅:
   - Π has a = b = P;
   - α has a = {x}, b = {y};
   - β has a = {y}, b = {x}.

   So the order-0 entries are α→α, β→β and the α, β diagonals, and every Π row and Π column costs
   ≥ 1.
3. Hence every term has order ≥ |Π|. Equality forces the α rows into α columns and the β rows
   into β columns at order 0, leaving Π rows for Π columns. Π→Π arcs do not exist (validity:
   |A_i∩B_j| ≥ 3), so Π is fixed.
4. On α×α: x ∈ A_i, y ∈ B_j, x ∉ B_j, y ∉ A_i, so W = (A_i−x)∩(B_j−y) and
   R_ij = K∖((A_i−x)∪(B_j−y)). This is J1 for α′ on K with (G₀, W₀). The same holds for β.
5. Converse of J1 on K: every (G′, W′) with G′W′ = 0 arises as (F₀, ⟨p_x,p_y⟩). ∎

The same argument works verbatim for e ≥ 2 with any outside points beyond P; it was checked
only for e = 2.

*Computed* (`p6det2.py`): exact ε-interpolation of det M on the P6-shaped subfamilies
Π_P∪α_P∪β_P of the (6,6) perfect-matching battery. The order is |Π| and the lowest coefficient
**equals** the predicted product in **15 / 15** cases.

*With o-items* (`p6det2_full.py`) the order is not |Π| (it ranges over |Π|−10 … |Π|+7 in 90
cases). Π items escape through o-items with x, y ∉ B (or ∉ A) along K-labelled arcs, at order 0.

### 7.3 Lemma L7 (o-separation with a restricted support) [proved by hand] and its obstruction

*Statement.* Let K = X∖P and H = 𝒯_K ∪ L, where L is the set of pairs W ⊆ K that label some arc
inside J_K but no arc touching an o-item. If F is supported on H, then det N^H_K =
Π_{i∉J} g_{T_i}π(R_i) · det N^H_K[J].

*Proof.* As in L1. An arc touching an o-item with label W ⊆ K has W ∉ L and W ∉ 𝒯, so F(W) = 0.
A cycle through an o-item would need P-labelled in- and out-arcs, which puts the item in J. ∎

Combining L7 with L6 needs F₀ supported on H with p_x, p_y ∈ rad F₀. The linear space
S(p) = {F on H : Fp_x = Fp_y = 0} has expected dimension |H| − 2n + 3. On the (6,6) perfect-matching
battery (`l7test.py`, 12 pair-outs) it is **0 in 11 cases**. In the one case with dim S > 0, the
lowest coefficient is again exactly Π_o diag · Π_Π(…) · det M_{α′} · det M_{β′}. So the
L6 + L7 reduction is correct but rarely applicable: in saturated cores most K-labels inside J also
label arcs touching o, so L is small.

**Status of item (2): not proved.** The target "saturated non-matching e = 2 core ⇒ some K has
det N_K ≢ 0" remains open. Only one route is checked and complete: L6 (o_P = ∅) and L6 + L7
(dim S(p) > 0).

### 7.4 Lemma L8 (soft merge = det-level shift) [proved by hand; computed 20/20]

*Statement.* For any y ≠ t, let s = s_{y→t} act on each set S by S ↦ S−y+t if y ∈ S ∌ t, and
leave S unchanged otherwise. Put N = #{sets A_i, B_j containing y and t}. With φ(y) = φ(t) + εd,

> det M(𝓕)(ε) = ε^N (det M(s𝓕) + O(ε)),

where M(s𝓕) is the literal (G3) matrix of the list s𝓕 at (φ̃, F), with φ̃(y) = d. **No validity of
s𝓕 is needed.** So det M(s𝓕) ≢ 0 implies det M(𝓕) ≢ 0.

*Proof.* φ(S) is unchanged if y ∉ S. If y ∈ S ∌ t, then φ(S) = φ(S−y+t) + ε·φ̃(S). If y, t ∈ S,
then φ(S) = ε·φ̃(S), because φ(t) repeats. M_ij = ⟨ι_Fφ(A_i), φ(B_j)⟩ is bilinear, so
M_ij = ε^{[y,t∈A_i]+[y,t∈B_j]}(M̃_ij + O(ε)), with M̃ the matrix of s𝓕 at (φ̃, F). Factor the
powers out of rows and columns. (φ̃, F) is generic, because φ(t) and d are independent. ∎

*Computed* (`shift.py soft`; exact interpolation, 20 (family, T-pair) cases at (5,6)). In the 4
cases with det M(s𝓕) ≠ 0 the order is N and the lowest coefficient equals det M(s𝓕). In the 16 with
det M(s𝓕) = 0 the order is > N. Shifting onto the **T-partner** usually kills the determinant,
since items with y ∈ S, t ∈ C get |A∩B| = 3. This is the "correction" the coordinator anticipated,
but it is not killed by L0; it vanishes identically.

### 7.5 Lemma L9 (push-out): an e → e−1 reduction for T-merge-free cores [proved by hand]

*Statement.* Let y ∈ X and let t₁, t₂, … be an order of X − y. Let 𝓕* replace y, in every set
S ∋ y, by the first t_k ∉ S. Then 𝓕* lives on X − y (excess e−1), and:
- (det level) det M(𝓕*) ≢ 0 ⇒ det M(𝓕) ≢ 0;
- (bound level) if 𝓕* is a valid family with m distinct items, the conjecture for 𝓕* (on |X|−1
  points) gives m ≤ f(a,b) for 𝓕.

*Proof.* The det level is L8 iterated along the flag φ(y) = φ(t₁) + ε₁(φ(t₂) + ε₂(φ(t₃) + …)).
After the k-th shift, every set still containing y contains t₁, …, t_k. Since no set is all of
X − y ∪ {y}, y disappears. The bound level is immediate: same type, same size, fewer points. ∎

- T-merge (L4) is the case "t₁ = y′ and no set contains both", together with validity.
- The search for an order making 𝓕* valid is combinatorial (`pushchain.py`: local search over
  orders minimising the number of violated conditions — |T*| ≠ 2, duplicates, labels in ↓𝒯*).
  Every hit is re-checked literally. The chain is iterated down to e = 1 and closed by the
  refereed O1 (U ≠ X) or Q♯ (U = X, not a perfect matching).

**Computed** (`pushchain.py`, 15–20 s of order search per family and level for the cores, 10 s
for the battery; `logs/pc_*.jsonl` give the pushed points). Every reduced family was asserted to
be literally valid, with m distinct items, on |X|−1 points.

| set | distinct | closed by push-out chain → O1 | → Q♯ | → Hole 1 | stuck | (T-merge chain, §4) |
|---|---|---|---|---|---|---|
| H's stored excess cores | 171 | 6 | 23 | 0 | 142 | 9 |
| H's generated cores, run 1 | 44 | 17 | 27 | 0 | 0 | 40 |
| H's generated cores, run 2 | 30 | 11 | 18 | 1 | 0 | 23 |
| survivors (copies of generated cores) | 3 | 3 | 0 | 0 | 0 | 0 |
| battery samples (9 files, ≤ 40 each) | 359 | 0 | 19 | 6 | 334 | — |

- **102 of the 245 distinct cores close unconditionally** (L9 + refereed O1 / Q♯), against 72 for
  T-merge. Push-out contains every T-merge closure here.
- By regime: 73 of the 201 regime-β cores (49 with U ≠ X, 24 with U = X) and 29 of the 44 regime-α
  cores, including **H's three survivors**, which each push out in one step to an excess-1 family
  with U ≠ X.
- Saturated adversarial families are mostly push-out-free (334 / 359). Like T-merge, the
  existence of a valid push-out is killed by adding items.
- **Status of item (3):** a general e → e−1 step exists at det level for *every* family (L9:
  det M(𝓕*) ≢ 0 ⇒ det M(𝓕) ≢ 0, for any y and any order). It is a *reduction* only when some 𝓕*
  is valid (or otherwise in a proved class). No order gives a valid 𝓕* on saturated cores, and
  𝓕* typically has items with |A∩B| ≠ 2, for which no det-level theorem is available.


## 8. Round 3 (coordinator: the push-out-free cores)

### 8.1 Which shifts break an item [proved by hand]

For one shift s_{y→t} (Lemma L8), look at an item (A, B) with T = A∩B.
- y ∈ T: T ↦ T − y + t if t ∉ A∪B or t lies on one side only, and T is unchanged if t ∈ T. So
  |T| = 2 is always kept.
- y ∈ S, t ∈ S∪T, or y ∈ C, t ∈ C∪T: the sets are unchanged.
- y ∈ S, t ∈ R (or y ∈ C, t ∈ R): the sets move and |T| = 2 is kept.
- **y ∈ S, t ∈ C, or y ∈ C, t ∈ S: |A∩B| becomes 3.** These are exactly the items in P6 split
  position for the pair {y, t}, whether or not {y,t} ∈ 𝒯. Such an item's diagonal entry vanishes;
  its row survives.

So a target t avoids T3 items iff no item splits {y,t}. In a push-out, an item breaks iff the first
target missing from A lies in B, or the reverse. Shifting onto the T-partner breaks all of α ∪ β for
that pair, which explains the 16/20 zeros of §7.4.

*Computed* (`residual.py`, `logs/residual_stored.jsonl`; the best push-out order found for 74 of
the 142 push-out-free stored cores):

| violations left | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| cores | 2 | 35 | 23 | 10 | 4 |

- The violation types: T3 only in 59 cores, T3 + a T-pair label in 5, a T-pair label only in 7,
  T3 + a singleton in 1, none in 2.
- det M(𝓕*) ≠ 0 (generic, exact) in 54 of 74. So L9's det-level step is alive on most
  "push-out-free" cores; what fails is validity of 𝓕*, almost always one or two T3 items.

### 8.2 Lemma L11 (one-sided push-out with free completion) [proved by hand]

*Statement.* Let y ∈ X, an order of X − y, and A*_i the pushed A-sets (Lemma L9). If there are
b-sets B′_i ⊆ X − y such that 𝓖 = {(A*_i, B′_i)} is a valid family of m distinct items for which
Lemma N holds, then m ≤ f(a,b). The same holds with A and B exchanged (pushed B-sets, free
A-sides).

*Proof.*
1. By Lemma R (refereed), m ≤ f as soon as the A-side c-vectors c_i = ι_Fφ(A_i) ∈ Λ^{a−2}(k^n) are
   linearly independent for some (φ, F). Only the A_i enter (CALBET_I Remark W).
2. With φ_ε(y) = Σ_k ε^{k−1}φ(t_k), every set S ∋ y has φ_ε(S) = ε^{k_S}(φ(S*) + O(ε)), where
   S* is the pushed set. The terms with t_k ∈ S vanish (repeated vector), and the first surviving
   one is S − y + t_k with t_k the first target ∉ S. So c_i(ε) = ε^{k_i}(ι_Fφ(A*_i) + O(ε)).
3. If the leading vectors are independent, so are the c_i(ε) for generic ε: a maximal minor is
   ε^{Σk}(nonzero + O(ε)).
4. Lemma N for 𝓖 says det[⟨ι_Fφ(A*_i), φ(B′_j)⟩] ≢ 0 for generic (φ, F) on X − y, so the leading
   vectors are independent. ∎

- *Bound-level form.* If 𝓖 is valid with m distinct items on |X| − 1 points, the conjecture for
  𝓖 gives m ≤ f directly. That is trivially true for *any* injective construction of 𝓖.
- **Caveat** (as referee 4 remarked for earlier criteria). For an explicit finite core, m ≤ f is
  already known by counting and by a generic evaluation of det M. What the counts below measure is
  the reach of a *canonical structural reduction*: push the A-sets, then complete freely.
- What the lemma adds over L9: the B-sides are only test vectors, so they may be re-chosen. A
  T3 item (A*∩B* = {s,t,u}) is repaired by dropping one of s, t, u from B′ and adding one of the e
  points outside A*∪B*.

*Search* (`repair.py`): the best push-out orders, then greedy single-point swaps on the free side
minimising the violation count, both sides tried. Recursion runs to e = 1 and closes with O1
(U ≠ X) or Q♯ (U = X, non-PM). The chain is a **bound-level** argument: every intermediate family
is valid with the same m on one point fewer, and the last one is bounded by a refereed theorem.
Det-level (c-vector) transfer along the chain needs consecutive steps to use the same side; this
is not claimed. Every family produced is re-checked literally valid with m distinct items.

**Computed** (`repair.py`, `retry.py`; `logs/rep_stored_*.jsonl`, `logs/rep2_*.jsonl`,
`logs/rep3.jsonl`, `logs/rep_bat_*.jsonl`).

| set | input | closed → O1 | → Q♯ | → Hole 1 only | stuck |
|---|---|---|---|---|---|
| stored cores that are push-out-free (L9) | 142 | 57 | 83 | 0 | **1** (#75) |
| generated run 2, L9 → Hole 1 only (#26) | 1 | 0 | 0 | 1 | 0 |
| battery samples, saturated: (6,6) PM / (6,6) PM+edge / (5,6) random, 24 each | 72 | 0 | 8 | 1 | 63 |

These are 30–60 s per family and level (150 s for the last 9, and 6 restarts for the last 3).

**Distinct cores closed by structural reductions: 243 of 245** (L9 or L11, down to e = 1, then O1
or Q♯; previously 102). The two left:
- **stored #75**: (5,6), m = 19, e = 2, U = X with a *connected* T-graph on all 11 points. It is
  regime β and non-matching, and neither push-out nor free completion was found.
- **generated run 2 #26**: (5,6), m = 66, |U| = 10 = n+1, 𝒯 a perfect matching of U. Every
  reduction found ends in Hole 1, the excess-1 perfect-matching case (K's residue).

On the *saturated adversarial* battery the method stalls: 8 of 72 close, and none of the 48
(6,6) families. Adding items destroys valid completions just as it destroys push-outs, so the
high count on H's cores reflects that those cores are far from saturated.

### 8.3 Item (b): o-items in the both-null degeneration — Theorem L10 [proved by hand; computed]

*Statement.* Let P = {x,y} ∈ 𝒯, K = X∖P, and H = 𝒯_K ∪ L (L as in L7). Let F₀ be supported on H
with rad F₀ ⊇ ⟨p_x, p_y⟩ (for example p_x, p_y in the radical of a generic form on H when
def(H) ≥ 2), and let F₁ be **generic with full support**. Then the lowest ε-coefficient of det M at
φ = [I | p_x, p_y], F₀ + εF₁, is

> Π_{i∈o} N_ii(F₀) · Π_{i∈Π} F₁(p_x,p_y)Λ(R_i) · det M_{α′}(F₀, W₀) · det M_{β′}(F₀, W₀),

at order |Π|, provided this product is nonzero.

*Proof.*
1. At order 0, an arc touching an o-item has a K-label outside H (it is not in L, and labels are
   not T-pairs) or a P-label. Both have order ≥ 1. So moving an o-item costs ≥ 1, and fixing it
   costs 0.
2. Inside J the argument is L6's: P-labels and the Π-diagonal have order 1, and K-labels in L have
   order 0.
3. A moved Π item costs ≥ 2 (out-arc and in-arc). The minimum |Π| is attained exactly by: o and Π
   fixed, α and β permuted internally through L-labels. ∎

*Computed* (`l7c.py`, 25 stored cores, every T-pair with def(H) ≥ 2). Whenever the predicted
product is nonzero, the order is |Π| and the lowest coefficient equals it (**3 / 3**). Otherwise
the product vanishes (166 cases): the radical vectors of a support-restricted form are special,
and the needed Λ(R_i) vanish. With F₁ restricted to H too, det ≡ 0, because F(ε) is then
degenerate for all ε.

So L10 makes the o-items lowest order on their own, and the factorisation is exact. But it reduces
to α′, β′ at a *special* point (F₀ restricted to H, W₀ = rad F₀), not to Lemma N for α′, β′, and the
product is rarely nonzero. **Item (b): factorisation proved, coverage negligible.**

## Files (`compute/calbet/l/`)

- `llib.py`: GF(2^16) (new modulus) with numba; J1 meet matrix; N_K; selftest against referee-4.
- `gen_l.py`: prescribed-T-graph candidate enumeration and maximal greedy growth.
- `battery_l.py`, `battery2.py`, `battery3.py`: the three adversarial objectives
  (`data/bat_*.jsonl`, `data/b2_*.jsonl`, `data/b3_*.jsonl`; logs `logs/*.out`).
- `stats_l.py`: battery statistics (`logs/stats_*.out`).
- `lemmaL0.py`: Lemma L0 check. `cert2p.py`, `run_bk.py`: Theorem L2 (full and block form).
- `pmpair.py`, `l3check.py`: Proposition / Theorem L3.
- `tmerge.py`, `tmerge_chain.py`: Lemma L4 and the chain to e = 1 (`logs/tmerge_chain_*.out`).
- `xcheck_r4.py`: independent check with referee-4's code and field.
- `pairout_small.py`, `cores_beta.py`, `l5orient.py`, `summarize_b23.py` (the two largest b2 files
  are stored gzipped).
- Round 3: `residual.py`, `repair.py`, `retry.py`, `l7b.py`, `l7c.py` (Theorem L10).
- Round 2: `epslib.py` (exact ε-interpolation), `p6det2.py`, `p6det2_full.py` (Theorem L6),
  `l7test.py` (L6 + L7), `shift.py` (Lemma L8 and push-out), `pushsearch.py`, `pushchain.py`
  (Lemma L9 chain; `logs/pc_*.jsonl`).
- `explore*.py`, `diag*.py`, `inspect_bk.py`: exploration and failure diagnosis.
