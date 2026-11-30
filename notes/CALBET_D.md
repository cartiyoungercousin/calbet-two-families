# Calbet two-families conjecture: fourth attack on Lemma N1 (agent D)

Notation as in CALBET.md and CALBET_C.md: n = a+b−2, T_i = A_i∩B_i, S_i = A_i\T_i,
C_i = B_i\T_i, Y_i = A_i∪B_i, 𝒯 = {T_k}, U = ∪𝒯, ↓𝒯 = {∅} ∪ {{u} : u ∈ U} ∪ 𝒯, so validity
says A_i∩B_j ∉ ↓𝒯 for i ≠ j. "Arc" (i,j): i ≠ j and |A_i∩B_j| ≤ 2. N_K is the matrix of
CALBET_C §10: φ|_K = id, generic ψ off K, Λ_K supported on 𝒯_K. Code and logs are in
`compute/calbet/d/`. Every random test is over GF(2^16), with a zero retried on fresh draws.

**Outcome: OPEN (sharpest remaining statement below).** Three things are new.

1. **Lemma N1 as stated is FALSE.** The statement takes K to be an n-subset of the ground set.
   Hand-checkable counterexamples exist at (a,b) = (4,5), (5,6), (5,8) and (6,7) (§1). The
   reduction survives: if K may also contain dummy basis vectors (points lying in no set),
   every family tested has a good K. The target is therefore **N1⁺** (§1).
2. **New proved certificates:**
   - Lemma X′: test sets may be chosen freely.
   - Proposition Q: covers ground sets of size n+1 with U = X, which Corollary O1 left open.
   - The exchange principle.
   - Corollary D2.
   - A Pfaffian obstruction for the external Proposition 4.
3. **External Proposition 4** (triangular symplectic criterion): the proof was re-derived and is
   correct.
   - My own solver certifies every family I have: 4 518 families, 0 failures, every certificate
     checked end to end.
   - That includes the N1 counterexamples, which needed a new matching-directed construction (§6).
   - Question 10 is not proved.

## 0. What was tested (data sets)

| set | families | source |
|---|---|---|
| stored non-restricted | 256 (344 with restricted) | `data/`, `b/data/`, `c/data/` (includes E1, E2, mdense, hardest a = 5) |
| referee generated, seed 1 | 42 non-restricted | `referee/t3_theorems.generated(1)` (`referee_fams.py`) |
| "hard", \|U\| ≤ n | 3 200 | `gen_hard.py`: random greedy with T-pairs in a small pool; Theorem O fails for **every** K ⊇ U; (a,b,N) = (4,4,8/9/10), (4,5,9), (4,6,10), (5,5,10/11), (5,6,11); 400 each, m ≤ 20 |
| \|X\| = n+1, U = X | 43 180 | `gen_np1.py`, (a,b) ∈ {(4,4), (4,5), (4,6), (5,5), (5,6), (5,7), (6,6)}, m ≤ 43 |
| 𝒯 a perfect matching of X, \|X\| = n+1 | 5 838 | `gen_pm.py`, (a,b) ∈ {(3,4), (3,6), (4,5), (4,7), (5,6), (5,8), (6,7)}, m ≤ 119 |

## 1. Lemma N1 is false when K must lie in the ground set [proved by hand; data in `data/n1_counterexamples.json`]

**Family type.**
- |X| = n+1 and 𝒯 is a perfect matching of X, so U = X.
- Then K = X − x for some x, and the partner v of x is isolated in 𝒯_K.

**Proof that det N_K ≡ 0.**
- Let i be an item with v ∈ A_i, and j an item with v ∈ B_j.
- Then v ∈ W := A_i∩B_j. Every term of (N_K)_ij has Q ⊇ W, so Q = {v,u}.
- Λ_K(e_v, ·) = 0, because no class of 𝒯_K contains v. Hence (N_K)_ij ≡ 0.
- So N_K has a zero block R×C, with R = {i : v ∈ A_i} and C = {j : v ∈ B_j}.
- Counting gives |R| + |C| − m = #{i : v ∈ T_i} − #{i : Y_i = X − v}.
- When this is positive, every permutation meets the block (Frobenius–König), and
  det N_K ≡ 0 identically.
- The four stored families have positive excess for **every** x:

| (a,b) | m | f | zero-block excess over the n+1 choices of x |
|---|---|---|---|
| (4,5) | 10 | 20 | 1,1,1,1,2,1,2,1 |
| (5,6) | 40 | 75 | 3,4,5,2,2,5,6,7,4,2 |
| (5,8) | 83 | 154 | 4,6,2,12,9,8,6,2,1,14,14,5 |
| (6,7) | 118 | 276 | 15,2,3,20,3,7,6,10,17,10,11,14 |

**Checks** (`save_cex.py`, `verify_pm.py`, `logs/verify_pm.jsonl`):
- The referee's literal checker confirms all four are valid.
- The zero blocks were checked entrywise.
- rank N_K < m for every x, by both my code and the referee's `rmat.KCtx`.
- The generic meet matrix M has full rank m, so **Lemma N itself is not contradicted**.
- In the whole perfect-matching set, **all 5 838 families fail N1 with K inside X** [computed].

**Repair (N1⁺).** Allow K ⊆ X ⊔ D, where D is a set of dummy points lying in no set.
- Equivalently: φ sends ≤ n points to coordinate vectors, and the basis is completed by free
  vectors. This is still a specialisation of generic φ, so N1⁺ ⇒ Lemma N ⇒ conjecture, with the
  same proof as the referee's item 7.
- For the four families, K = X − P + d (P a T-pair, d a dummy) gives det N_K ≠ 0.
- In `gen_pm.py` the dummy K fixed all 5 838 families [computed].
- The coverage statements in CALBET_C §8–§10 are unaffected: they only ever use particular K.

## 2. Sharpened conjecture: which K [computed]

**(N1-U) When |U| ≤ n, every K ⊇ U works.** `allK.py` and `gen_hard.py` checked every K ⊇ U
inside X:

| set | families | every K ⊇ U gives det N_K ≠ 0 |
|---|---|---|
| stored with \|U\| ≤ n | 176 | 176 |
| hard (Theorem O fails for all K ⊇ U) | 3 200 | 3 200 |
| referee seed 1 | 30 | 30 |

- The K-free form **N_U** puts K = U ∪ dummies, so every non-U point is generic. It held on
  3 200 / 3 200 (`test_union.py`).
- N_K for any K ⊇ U is a specialisation of N_U, so **N_U ≢ 0 is the weakest form for |U| ≤ n.**

**(Union rule)** In general, let K_0 = ∪𝒮 for an inclusion-maximal 𝒮 ⊆ 𝒯 with |∪𝒮| ≤ n, and add
dummies.
- Such a K_0 always satisfies O′ condition (a): every point of K_0 lies in a pair of 𝒯_{K_0}.
- So every diagonal top part is nonzero.

| set | some maximal union works | all maximal unions work |
|---|---|---|
| stored | 256 / 256 | 249 / 256 |
| hard | 3 200 / 3 200 | 3 200 / 3 200 |
| \|X\| = n+1 and perfect-matching samples | 1 200 / 1 200 | 1 199 / 1 200 |
| referee seed 1 | 42 / 42 | (not recorded) |

**Where the difficulty sits.**
- Among stored families with |U| ≤ n, all 23 that Theorem O misses for every K ⊇ U have
  **|U| = n** (`supU_survey.py`). Then K = U, there is no free coordinate, and O-Y0 (§3d) cannot
  help.
- In the generated data, |U| < n cases with cycles also occur.

## 3. New proved certificates

### (a) Lemma X′ (free test sets) [proved by hand]

Statement:
- Let K be an n-set (with dummies allowed) satisfying O′ condition (a).
- For each i, choose **any** b-set B̂_i with A_i∩B̂_i = T_i.
- Let H be the digraph with k → i (k ≠ i) iff W = A_k∩B̂_i has |W| ≤ 2 and (W ∈ ↓𝒯 or W ⊄ K).
- If H is acyclic, then |I| ≤ f.

Proof:
1. Put X_ki = Λ_K(φA_k ∨ φB̂_i) = ⟨ι_Λ φA_k, φB̂_i⟩, taking 𝒯_K-top parts as in O′.
2. Suppose W ⊆ K and W ∉ ↓𝒯. The three positions of Q (exhaustive, as in the referee's item 6):
   - Q ⊆ K: this needs Q ∈ 𝒯_K with Q ⊇ W, so W ∈ ↓𝒯.
   - Q = {y,v} with y ∉ K: this needs v ∈ U_K and W ⊆ {v}.
   - Q ⊆ X\K: this needs W = ∅.
   All three are excluded, so X_ki ≡ 0. If |W| ≥ 3, there is no admissible Q.
3. Diagonal: Q = T_i is forced, and the top part is nonzero by (a).
4. If H is acyclic, X is triangular with nonzero diagonal. So the rows ι_Λ φA_k are independent,
   and m ≤ rank ι_Λ ≤ g(n, a−2) = f by (G3) and Lemma R.
5. Only the A's are used. The B̂'s are test vectors and need **not** be valid.
6. Theorem O′ is the case B̂ = B.
7. The A-side version (choose Â_i, keep the B's) follows by the symmetry of the meet.

Coverage (`lemmaX.py`, `lemmaX_gen.py`, `lemmaX_np1.py`):
- stored |U| ≤ n: 167 / 176 (Theorem O alone gives 153);
- hard: 2 997 / 3 200, with every a = 5 configuration ≥ 399 / 400;
- |X| = n+1 samples: 450 / 450.
- It is not universal: all 9 stored failures have |U| = n.

### (b) Exchange principle [proved by hand, immediate]

- Validity of (A, B̃) with the same T's splits into independent conditions, one per j:
  B̃_j ∈ 𝔅_j = {B : |B| = b, B∩A_j = T_j, A_i∩B ∉ ↓𝒯 for all i ≠ j}.
- So each B_j may be replaced independently, giving a valid family of the same size. The same
  holds for the A's.
- Any proved theorem may then be applied to the exchanged family.
- Computed (`exchange.py`, `exchange2.py`):
  - a one-sided exchange reaching an acyclic D_K exists for 252 / 256 stored families;
  - two-sided local search gives 255 / 256;
  - the remaining family is `greedy_a4_b4_N8_s1_e0` #1, with a = 4.

### (c) Proposition Q: |X| = n+1 with U = X, the case Corollary O1 left open [proved by hand]

Set-up:
- K = X − x, I_x = {i : x ∈ T_i}, T_i = {x, v_i}, p = φ(x), q = Λ_K(p, ·).
- Points: r_i = X\Y_i, and for i ≠ j in I_x with |A_i∩B_j| = 2, A_i∩B_j = {x, w_ij}. These w_ij
  are the **cross points** Z_x.

Proof:
1. Every cycle of D_K lies in I_x: a vertex on a cycle has x ∈ A and x ∈ B.
2. So det N_K = Π_{i∉I_x} λ_{T_i} det φ(Y_i) · det N[I_x].
3. Inside I_x, (N_K)_ij = q_{w_ij} p_{r_ij} with {r_ij} = X\(A_i∪B_j), and the diagonal entry is
   q_{v_i} p_{r_i}.
   - Proof: Q = W is forced, and Z = A_i∪B_j because x, w ∈ B_j.
   - Checked numerically on 62 962 entries; the block factorisation was checked on 3 900
     (family, x) pairs (`checkQ.py`).
4. Validity gives w_ij ∉ N_𝒯(x), so v_i ∉ Z_x.
5. Specialise λ_c = 0 for every class meeting Z_x. This applies only to the factor det N[I_x],
   which is a separate polynomial.
   - Then q_w = 0 for w ∈ Z_x, and the block becomes diagonal.

**Proposition Q.** Suppose some x has the property that every T-neighbour v of x has a
T-neighbour other than x outside Z_x. Then |I| ≤ f.
- Coverage: 43 179 / 43 180 random families (`propQ.py`). The only failure is a perfect-matching
  family.

**Q⁺.** The 2-form may also contain "fake" pairs {v, s}, with s ∉ Z_x and {v, s} not a 2-element
cross intersection inside K. The arc analysis is unchanged.
- Q⁺ also certifies 473 / 600 of the perfect-matching samples (`propQplus.py`).
- The perfect-matching case is completed by §6 (computationally, not by a proof).

### (d) O-Y0 and the merge reduction [proved by hand]

- **O-Y0.** For K ⊇ U and Y0 ⊆ X\K, set the U-coordinates of ψ(y) to 0 for y ∈ Y0.
  - Every arc whose W meets Y0 dies.
  - The diagonal survives iff a Hall condition holds.
  - If the remaining arcs are acyclic, the bound holds.
  - On stored data it adds nothing beyond Theorem O.
- **Merge.** Merging an outside point into a non-co-occurring point of K\U, or into another
  outside point, keeps validity (G1), and its N_K is a specialisation.
  - So N1-U may assume merge-reduced families.

### (e) Corollary D2 [proved by hand]

Statement: if the arcs (i,j) with A_i∩B_j ⊆ U form an acyclic digraph, then |I| ≤ C(n−2, a−2).
This is the Füredi value, which is stronger than f.

Proof (Proposition 4 with d = 2):
- Make every non-U point a ghost, and give the U-points generic vectors in F².
- Backward arcs then have a ghost in W, or W ⊆ U. The latter can be avoided by a topological
  order.
- (a) holds by genericity. (b) holds because φ̄(T_i) already spans F².
- F has rank 2, so rank ι_F = C(n−2, a−2).

Sanity check (`d2check.py`): 806 of 4 594 families satisfy the hypothesis, with 0 violations of
the bound.

## 4. External Proposition 4 (triangular symplectic criterion)

**The proof is correct** [re-derived].
- With φ = (φ̄, ρ) and F the pullback of ω, F(φQ) = ω(φ̄Q).
- Diagonal: Q = T_i is forced, giving M_ii = ω(φ̄T_i)·det φ(Y_i). The determinant is ≠ 0 iff
  rank φ̄(Y_i) = d, which is (b).
- A backward arc has every term killed by (c).
- Condition (c) never involves a T-pair, since W ⊆ Q ∈ 𝒯 would violate validity, so it does not
  conflict with (a).
- rank M ≤ g by (G3) and Lemma R.
- WLOG ω is nondegenerate: a radical direction can be moved into ρ.

**Gram form.**
- Put G = φ̄ᵀωφ̄, an alternating X×X matrix.
- The conditions become: G ≠ 0 on 𝒯; G = 0 on the backward-arc pairs Z_≺; rank G ≤ n; and
  rank G[Y_i, ·] = rank G.
- φ̄ is recovered by a symplectic factorisation (the referee's `symplectic_psi`).

## 5. Solver and results for Proposition 4 (`tri.py`, `run_tri.py`, `pfsolve.py`, `pfmu.py`)

**Search.**
- Orders: min-feedback greedy with noise, plus random orders (exhaustive mode is available for
  small m).
- Ghosts: the forced singleton-arc points, no ghosts, or random extra ghosts. Only non-U points
  are used as ghosts.
- d: every even value ≤ n.
- Placement: live points are placed generically in the ω-orthogonal complement of their already
  placed Z-neighbours.

**End-to-end check.**
- M is built with the referee's `rmat.Ctx` from φ = (φ̄, ρ) and F the pullback of ω.
- It must satisfy M_ij = 0 for all j ≺ i, and det M ≠ 0.

| set | families | certified | of which diagonal | end-to-end failures |
|---|---|---|---|---|
| priority: the 9 left by O′ + C1 (CALBET_C §8), the 12 mdense (4,4,9) m = 5 families including E2 (#1) and #1–#3, E1, the hardest a = 5 family | 15 | 15 (d = 2: 3, 4: 10, 6: 2) | 0 | 0 |
| all stored | 344 | 344 | 14 | 0 |
| hard + \|X\| = n+1 samples | 4 100 | 4 100 | 6 | 0 |
| perfect-matching samples | 70 | 58 generic + 12 by §6 = 70 | 0 | 0 |
| N1 counterexamples (§1) | 4 | 1 generic + 3 by §6 = 4 | 0 | 0 |

- The generic solver failed on the larger perfect-matching families even at 150 s per family.
- Those failures were search failures: the matching-directed construction of §6 solves each of
  them in under 0.1 s.
- No family robustly fails, so there is nothing to report under item (3) of the request.

## 6. Pfaffian constraint, the matching-directed construction, and a necessary condition

**Pfaffian lemma** [proved by hand]. Assume |X| = n+1 is even, U = X, and 𝒯 is a perfect matching.
1. G is (n+1)×(n+1) alternating of rank ≤ n, so Pf G = 0 (in char 2, det = Pf²).
2. Pf G = Σ_μ Π_{e∈μ} G_e, summed over perfect matchings μ of X avoiding Z_≺.
3. The 𝒯-term is nonzero by (a). Every W is a pair (U = X), so Z_≺ = the labels of backward arcs.
4. Hence **Proposition 4 needs a perfect matching μ ≠ 𝒯 whose labelled arcs form an acyclic
   digraph.** In any order, a cycle among μ's arcs has a backward arc, which kills μ's term.

**Construction (used in `pfmu.py`).**
1. Pick such a μ and order the items topologically along μ's arcs.
2. Take G generic on the complement of Z_≺.
3. Solve the Pfaffian, which is multilinear, for one entry: G_e = Pf(G|_{G_e=0}) / Pf(G − e),
   using Pf = √det.
4. Factorise G symplectically.

This certified all 24 perfect-matching cases tried, all with end-to-end checks (`logs/tri_pfmu.jsonl`).

**Counting.** Good μ are plentiful in random data: the minimum over 2 442 perfect-matching
families is 10 / 14 at (3,4) and 100 / 944 at (5,6) (`scan_mu.py`).

**SAT search for an obstruction** (`pfsat.py`). Fix the perfect matching on [n+1]; require every
μ ≠ 𝒯 to have a directed cycle of μ-arcs (encoded as a nonempty min-out-degree-1 subgraph).

| (a,b) | result |
|---|---|
| (3,4) | **UNSAT** |
| (3,6) | **UNSAT** |
| (4,5) | **UNSAT** (36 s) |
| (4,7), (5,6) | launched with a 900 s cap; unresolved when this note was written (no line in the result logs) |

- So the Pfaffian route to a counterexample to Question 10 is closed on 8 points.
- Conjecture (suggested by UNSAT): when 𝒯 is a perfect matching of n+1 points, some second
  perfect matching always has acyclic labelled arcs.

## 7. Question 10: status

**Not proved.** What I can say:
- Its d = 2 case is exactly Corollary D2.
- Its "all non-U points ghost" case is: an order with Gram completion on U, zeros on the
  backward U-labelled arcs, and spans by Y_i∩U. Theorem U and U* are diagonal instances.
- The stress point is correct, and it is quantitative. An item with Y_i∩U = T_i and all non-U
  points ghosts forces d = 2, hence the bound C(n−2, a−2).
  - So any family with such an item and m > C(n−2, a−2) needs live non-U points.
  - No stored family has m that large together with this structure.
- No robust failure was found: 4 518 families, 0 failures.
- The one necessary condition found (the Pfaffian, §6) is satisfiable on every family tested, and
  SAT-provably cannot fail on 8 points.

## 8. Sharpest remaining statements

1. **N1⁺ (repaired N1).** For every valid family there is K_0 ⊆ X with |K_0| ≤ n, completed by
   dummies, with det N ≢ 0. Data support taking K_0 = ∪𝒮 for a maximal 𝒮 ⊆ 𝒯 (§2).
2. **N_U (|U| ≤ n).** With φ|_U = identity, every non-U point generic and Λ supported on 𝒯,
   det ≢ 0. The core case is |U| = n.
3. **Question 10** (Proposition 4 always applies). It is combinatorial and has the strongest
   evidence of all candidates.
4. **|X| = n+1 with U = X.** This is proved under Proposition Q or Q⁺. The open part is
   perfect-matching-like T-graphs, where every vertex has a leaf neighbour or blocked partners.

## Files (`compute/calbet/d/`)

- Shared helpers: `common.py` (N_K evaluator; cross-checked against the referee's on 55 902
  entries by `xcheck.py`).
- N1 tests: `allK.py`, `rowind.py`, `supU_survey.py`, `thmOY0.py`, `show.py`.
- Generators: `gen_hard.py`, `gen_np1.py`, `gen_pm.py`.
- Counterexamples: `zeroblock.py`, `save_cex.py`, `verify_pm.py`.
- Certificates:
  - Lemma X′: `lemmaX*.py`;
  - exchange: `exchange*.py`;
  - Proposition Q: `propQ.py`, `propQplus.py`, `checkQ.py`;
  - Corollary D2: `d2check.py`;
  - union rule: `test_union.py`;
  - referee families: `referee_fams.py`.
- Proposition 4: `tri.py`, `run_tri.py`, `pfsolve.py`, `pfmu.py`, `pfobs.py`, `scan_mu.py`,
  `pfsat.py`.
- Data: `data/n1_counterexamples.json`. Logs: `logs/` (JSON lines, no absolute paths).
