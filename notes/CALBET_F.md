# Calbet two-families conjecture: the splitter-free base case (agent F)

Notation as in CALBET.md and CALBET_C/D/E.md: n = a+b−2, T_i = A_i∩B_i, S_i = A_i\T_i,
C_i = B_i\T_i, Y_i = A_i∪B_i, 𝒯 = {T_k}, U = ∪𝒯, ↓𝒯 = {∅} ∪ {{u} : u ∈ U} ∪ 𝒯.
Validity: A_i∩B_j ∉ ↓𝒯 for i ≠ j. r_i = the point of X\Y_i when |X| = n+1. Code and logs are in
`compute/calbet/f/`. Random tests are over GF(2^16), as before.

## Outcome: **OPEN (sharpest statement)**

No proof, and no counterexample. What is new:

1. **The induction is airtight at the level of the BOUND**, with base cases a ≤ 4 and
   restricted (§1) [proved by hand].
   - At the det M level (Lemma N), Theorem 4 is **not** a valid base case: it bounds m, it does
     not prove det M ≢ 0. E's Corollary in §3 is correct, but only with base a = 2 or b = 2.
   - The det-free bound-level split makes Lemma GS unnecessary for the conjecture.
2. **Two stronger bound-level reductions** [proved by hand], both strictly generalising the
   splitter (§2):
   - **Lemma SD (shrinking decomposition):** split I into two parts and delete one S-point from
     each A_i of the first part and one C-point from each B_i of the second.
   - **Lemma XS:** exchange moves that turn a non-U point into a splitter.
   - *Consequence.* The conjecture is equivalent to the bound for **cores**: valid families with
     a ≥ 5 that admit no merge, split, shrink or XS step and are not covered by R, O1 or U.
3. **Measurement** [computed]. Over 28 869 families with a ≥ 5 and non-restricted ground sets,
   the cores are:
   - essentially U = X with |X| = n+1;
   - plus 171 small cores (m ≤ 30): 118 with U = X and excess 2, and 53 with 1–3 non-U points
     and excess 2–3.
4. **U = X, |X| = n+1** (§4).
   - **Criterion P** [proved by hand]: a purely combinatorial matching-plus-order condition that
     implies the bound.
   - It certifies **all 7 751 odd-|X| cores** [computed, exact combinatorial check]. 150/150 are
     re-checked end to end with the referee meet matrix.
   - The general existence statement, **Conjecture P**, is open.
   - Even |X|: the perfect-matching (PM) cores are E's Theorem E-PM. The generic form of
     Criterion P certifies 85 of the 426 even cores whose 𝒯 has no perfect matching. Everything
     else was certified by Proposition E on samples: **621/621** (§4.4).
5. **The reviewer's rank-deficit idea (4) is refuted** [computed + proved by hand] (§5).
   - Valid non-restricted, splitter-free families exist at (5,5) with m = 45.
   - Every ω of rank ≤ 6 gives bound 40 < 45, so their certificates need rank 8 = 2(a−1).
   - For the same reason, counting (idea 2) cannot give a deficit larger than 3 at (5,5) for
     splitter-free families.

No family in any data set fails any certificate. There is no COUNTEREXAMPLE item.

---

## 1. The splitter induction, verified (bound level)

**Lemma S (splitter)** [proved by hand]. Let x ∉ U lie in every Y_i. Put
I_A = {i : x ∈ A_i} and I_B = {i : x ∈ B_i}. Since x ∉ T_i, I = I_A ⊔ I_B. Put

- 𝓕₁ = {(A_i − x, B_i) : i ∈ I_A}, of type (a−1, b);
- 𝓕₂ = {(A_i, B_i − x) : i ∈ I_B}, of type (a, b−1).

Both families are valid.

*Proof.*
- *Types.* (A_i−x)∩B_i = T_i and A_i∩(B_i−x) = T_i, both of size 2.
- *Intersections in 𝓕₁.* For i ≠ j in I_A, x ∉ B_j, so (A_i−x)∩B_j = A_i∩B_j.
- *Intersections in 𝓕₂.* For i ≠ j in I_B, x ∉ A_i, so A_i∩(B_j−x) = A_i∩B_j.
- *Down-sets.* The T-sets of 𝓕₁ and 𝓕₂ are subsets of 𝒯, so ↓𝒯₁, ↓𝒯₂ ⊆ ↓𝒯. ∎

**Counting identities** [proved by hand; computed for 3 ≤ a ≤ 39, a ≤ b ≤ 44].

- For b > a: f(a−1,b) + f(a,b−1) = f(a,b).
  - All three are g-values by (I2): b ≥ a−1 for the first, b−1 ≥ a for the second.
  - Then use g(n−1,a−3) + g(n−1,a−2) = g(n,a−2), which is Pascal on the alternating sum.
- For b = a: 𝓕₂ is transposed to type (a−1, a); transposition preserves validity (the condition
  is symmetric in A and B). Then **f(a,a) − 2 f(a−1,a) = 2^{a−2}** for a ≥ 3.
  - By (I1), f(a,a) = C(2a−4,a−2) + 2f(a−1,a−1) and f(a−1,a) = C(2a−5,a−3) + 2f(a−2,a−1).
  - Since C(2a−4,a−2) = 2C(2a−5,a−3), the difference D(a) satisfies D(a) = 2D(a−1).
  - D(3) = f(3,3) − 2f(2,3) = 4 − 2 = 2.
  - Example: 2·f(4,5) = 40 = 48 − 8.

**Induction** [proved by hand]. Let P(s) say: m ≤ f(a,b) for every valid family of type (a,b) with
a ≤ b and a+b = s.

- *Base cases* (bounds, not det statements):
  - a = 2: A_i = T_i, so A_i∩B_j ⊆ T_i ∈ ↓𝒯, and m ≤ 1.
  - a = 3: Bollobás.
  - a = 4: Theorem 4.
  - Any restricted family: Theorem R.
- *Step.* A family with a splitter has m ≤ f(a−1,b) + f′(a,b−1) ≤ f(a,b), using P(s−1). Here f′
  is the transposed value when b = a.
- *Conclusion.* **The conjecture follows from the bound for splitter-free valid families with
  5 ≤ a ≤ b.**
- This is the reviewer's item (1). I re-derived it independently, and I agree, including
  "equality iff b > a".

**On E's det-level version.** E's Corollary in §3 (det M factorises) proves Lemma N from
splitter-free Lemma N, with base cases a = 2 or b = 2 and restricted (R′). It is correct as
stated.
- The brief's base case "a ≤ 4, Theorem 4" is valid only in the bound-level induction above.
- Lemma N is not proved for a = 3 or a = 4 in these notes.
- The bound-level induction needs neither Lemma GS nor Lemma N.

**Merge (G1)** [proved by hand; the reviewer's item (2)]. Merge two non-U points x, y that lie in
no common Y_i.
- Each set contains at most one of them, so sizes are unchanged. T-pairs are unchanged, so 𝒯 and
  U are unchanged.
- A_i∩B_j either is renamed, or gains the merged point (when x ∈ A_i, y ∈ B_j, or the reverse),
  which is a non-U point. A set gaining a non-U point is not in ↓𝒯.
- A new diagonal point would need x, y ∈ Y_i, which is excluded. So validity and m are preserved.
- Hence WLOG every two non-U points co-occur in some Y_i. Merging can create splitters.

## 2. Stronger reductions: shrinking decompositions and exchange-splitters

**Lemma SD (shrinking decomposition)** [proved by hand]. Suppose I = I₁ ⊔ I₂, with s_i ∈ S_i for
i ∈ I₁ and c_i ∈ C_i for i ∈ I₂, such that both of these are valid:

- 𝓕₁ = {(A_i − s_i, B_i)}_{I₁};
- 𝓕₂ = {(A_i, B_i − c_i)}_{I₂}.

Then m ≤ f(a,b), assuming P(a+b−1). For b = a this is strict: m ≤ f(a,a) − 2^{a−2}.

*Proof.* Deleting an S-point keeps |T_i| = 2. Validity of 𝓕₁ and 𝓕₂ is assumed. Then count as in
Lemma S. ∎

- A splitter x is the case s_i = x, c_i = x.
- *SAT form* (`shrinkx.py`, exact: each part uses its own down-set). Put
  Bad₁(i,s) = {j : (A_i−s)∩B_j ∈ ↓𝒯}. Then "i ∈ I₁ with s" forces Bad₁(i,s) ⊆ I₂.
- The conservative version (`shrink.py`) checks against the full ↓𝒯 and is pairwise.
- *Checks.* Every decomposition found is re-checked with the referee's literal validity checker
  (all k); no failures.
- *A one-line special case.* If every item has an S-point whose deletion keeps every A_i∩B_j out
  of ↓𝒯, then m ≤ f(a−1,b).

**Lemma XS (exchange-splitter)** [proved by hand]. Fix x ∉ U and I₀ = {j : x ∉ Y_j}. For j ∈ I₀:

- an *A-move* replaces A_j by T_j ∪ {x} ∪ R, with R ∩ B_j = ∅ and |R| = a−3. It is admissible if
  the new A_j meets every B_i (i ≠ j, x ∉ B_i) outside ↓𝒯;
- a *B-move* is the same on the B side.

If every j ∈ I₀ has an admissible move, applying all of them gives a valid family of the same type
and size in which x is a splitter.

*Proof.*
- *Mixed pairs.* If A_j was moved and B_k was moved, both contain x, which is a non-U point.
- *Other pairs.* Every other new intersection is the one checked against an original set, or it
  contains x.
- *Diagonal and 𝒯.* A_j∩B_j = T_j is kept, and 𝒯 is unchanged.
- So the moves are mutually independent. ∎

The reducer re-checks validity of every exchanged family.

**Reduction theorem** [proved by hand]. Call a valid family a **core** if:
- a ≥ 5 (after transposing to a ≤ b);
- it is not restricted;
- it is not covered by Corollary O1 (|X| = n+1 with U ≠ X) or Theorem U;
- after maximal greedy merging, it has no splitter, no shrinking decomposition and no XS move-set.

If every core satisfies m ≤ f, the conjecture holds. Every step is a bound-level reduction to
smaller types, by induction on a+b.

## 3. Measurement [computed; `reduce.py`, logs `reduce_*.jsonl`, `*.out`]

The recursion applies, at each node: leaf tests (m ≤ 1, a ≤ 4, R, O1, U), then merge, split,
shrink (SAT) and XS. Counts below are for a ≥ 5 and non-restricted at the top level.

| set | a ≥ 5 non-restricted | fully reduced | with a core |
|---|---|---|---|
| stored | 88 | 60 | 28 |
| referee seed 1 | 10 | 6 | 4 |
| hard (D) | 1 200 | 1 187 | 13 |
| np1 (D, \|X\| = n+1, U = X) | 23 881 | 12 929 | 10 952 |
| pm (D, 𝒯 a perfect matching) | 3 652 | 2 | 3 650 |
| stress_near (E) | 34 | 31 | 3 |
| hard_stress_6_6 (E) | 1 | 1 | 0 |
| N1 counterexamples (D) | 3 | 0 | 3 (PM, E-PM certified) |

- E's `stress_exceed` families and `pm_no_disjoint_mu` have a = 4, so Theorem 4 covers them at the
  bound level.

**Core types** (a, b, excess = |X|−n, non-U count):

| core type | count |
|---|---|
| U = X, excess 1, odd \|X\| | 7 751 (np1 7 730 + stored 19 + referee 2) |
| U = X, excess 1, even \|X\|, 𝒯 a PM | 3 650 (+ 3 duplicates from the cex set) |
| U = X, excess 1, even \|X\|, 𝒯 ⊋ some PM | 2 652 |
| U = X, excess 1, even \|X\|, 𝒯 without a PM | 426 |
| U = X, excess 2 | 118 (np1 116, stored 2) |
| non-U present, excess 2–3 | 53 (np1 32, hard 13, stored 5, stress_near 3) |

- All cores outside the excess-1 rows have m ≤ 30.
- This confirms the reviewer's item (3). The real target is U = X at |X| = n+1, together with a
  thin set of small excess-2/3 cores.
- Shrinking does most of the work: it was used in 13 081 np1 and 802 hard reductions, against
  4 152 and 524 splits. XS moves were rarely needed (7 uses in total).

## 4. U = X, |X| = n+1

When U = X, every singleton is invalid. So for i ≠ j, |A_i∩B_j| ≥ 2, every arc is a pair arc, and
its label W_ij is a non-T pair. Proposition 4 (D §4; E Prop. E) then needs only a Gram matrix G
with:

- G ≠ 0 on 𝒯;
- G = 0 on the backward labels;
- rank G ≤ n;
- rank G[Y_i, X] = rank G for every i.

### 4.1 Criterion P [proved by hand]

Let U = X and |X| = n+1. Suppose there are a linear order ≺ on I and a graph H on X such that:

1. 𝒯 ⊆ H, and H contains no label W_ij of a backward arc (j ≺ i);
2. ν(H) ≤ n/2, which is automatic when |X| is odd;
3. every r_i is missed by some maximum matching of H.

Then m ≤ f.

*Proof.*
1. Let G be the generic alternating matrix (Tutte matrix) supported on H, over GF(2)(t). Then
   rank G = 2ν(H) =: d ≤ n.
2. Factor G = φ̄ᵀωφ̄ with φ̄ : X → F^d and ω nondegenerate.
3. (a) holds: G_T = t_T ≠ 0.
4. (c) holds: backward labels lie outside H, and every backward arc is a pair arc because U = X.
5. (b): ν(H − r_i) = ν(H), so
   rank G[X−r_i, X] ≥ rank G[X−r_i, X−r_i] = 2ν(H−r_i) = d.
   Since rank G[Y_i, X] = rank φ̄(Y_i), φ̄(Y_i) spans F^d.
6. Proposition 4 applies (proof re-derived by D, verified). ∎

- *Odd |X|.* Condition 3 just says that H − r has a perfect matching for every r ∈ R = {r_i}.
- *General excess.* The same proof works with "H − (X\Y_i) has a matching of size ν(H)" in place of
  condition 3, and 2ν(H) ≤ n.

**Corollary (order-free form)** [proved by hand]. Let |X| = n+1 be odd and U = X. Suppose
H₀ = 𝒯 ∪ {pairs that label no arc} has a perfect matching of X − r for every r ∈ R. Then m ≤ f.
- The case H₀ = 𝒯 is Theorem U*.
- Coverage on a 420-core sample: 233 (U*: 105). It is **not** sufficient alone (`freeedge.py`).

### 4.2 Computation (`critP.py`, `critP_e2e.py`)

- *Search.* CP-SAT finds an order (integer positions) and a perfect matching μ_r of X − r for each
  r ∈ R. Each non-T edge used by some μ_r must label forward arcs only. The objective minimises
  the number of non-T edges used.
- *Independent re-check.* Every solution is re-checked combinatorially: the matchings, H ⊇ 𝒯, and
  every used label being forward.

| odd \|X\| = n+1, U = X cores | (5,5) | (5,7) | (6,6) | total |
|---|---|---|---|---|
| certified by Criterion P | all | all | all | **7 751 / 7 751** |

- Non-T edges needed on the 420-core sample: 0 in 105, 1 in 234, 2 in 76, 3 in 5.
- Each solve takes at most 0.06 s.
- *End to end.* On 150 random cores:
  - G takes random GF(2^16) weights on 𝒯 ∪ used edges;
  - φ̄ is its symplectic factor;
  - the meet matrix is the referee's (via D's `tri.end_to_end`).
  - Result: M_ij = 0 for j ≺ i and det M ≠ 0, **150/150**, with d = n.

**Conjecture P (sharpest open form of the odd case)** [open]. Let |X| = n+1 be odd and U = X, for
a valid family. Then there is a linear order on I such that, for every r ∈ R, X − r has a perfect
matching using T-pairs and labels of forward arcs only.
- With Corollary O1, this would settle every ground set of odd size n+1.
- No uniform rule was found:
  - the order-free version fails;
  - used edges are sometimes labels of no arc, and sometimes labels of 1–3 arcs with mixed
    r-classes.

### 4.3 Even |X| = n+1

- In 6 302 of the 6 728 even cores, 𝒯 has a perfect matching. Then generic G on any H ⊇ 𝒯 is
  nonsingular, and condition 2 of Criterion P fails. A non-generic (Pfaffian) G is forced, as D
  showed for 𝒯 a perfect matching.
- **PM cores** (𝒯 a perfect matching): these are E's Theorem E-PM (a good disjoint μ). E
  certified all 21 032 of D's PM families, which contain these cores.
  - Re-checked here on a 50-core sample: 50/50 (15 by Proposition E, 35 by the E-PM
    construction).
- **Even cores with 𝒯 lacking a PM (426)** (`critP_even.py`): Criterion P in generic form
  (order, H with no perfect matching enforced by lazy cuts, each r missed by a maximum matching,
  checked with networkx) certifies 85. For 266 it is UNSAT; 75 were undecided after 40 cut
  rounds.
- **The other even cores:** see §4.4.
- The open statement is D's matching conjecture plus E's kernel-support condition
  (CALBET_E §4), extended from PM 𝒯 to 𝒯 ⊇ PM.

### 4.4 All other cores (`certify_cores.py`, E's Proposition E solver, 30 s each)

The remaining jobs are:
- all 171 cores with excess ≥ 2 or with non-U points;
- a 400-core random sample of the 3 078 even non-PM |X| = n+1 cores;
- the 50 PM-core sample.

Results are in `logs/certify_cores.jsonl`. **All 621 are certified, with end-to-end meet-matrix
checks:**
- excess ≥ 2 or non-U: 171/171;
- even non-PM sample: 400/400;
- PM sample: 50/50.

Every certificate is Proposition E, except 35 PM cores certified by E-PM.

## 5. The rank-deficit idea and counting (the reviewer's item (4); ideas (2), (4))

**B(n,k,d)** := rank(ω∧ : Λ^k → Λ^{k+2}) on GF(2)^n for ω of rank d. This is the bound a
certificate of rank d gives (k = a−2) [computed exactly, `lowrankB.py`; a check of (B\*), CALBET_C].
- B = f exactly when d ≥ 2(a−1).
- Below that: (5,5): d = 2, 4, 6 give 20, 32, 40 (f = 48); (5,6): 35, 55, 67 (f = 75);
  (6,6): 70, 110, 134, 150 (f = 166).

**Refutation** [computed; validity re-checked with the referee checker].
- The stored families `b/data/addout_a5_b5.json#0` and `b/data/tcp_a5_b5_t1.json#0` have:
  (5,5), m = 45, |X| = 9 = n+1, |U| = 8, no splitter.
- `greedy_a5_b5_*` gives m = 43 or 44 on 9 points, and (5,6) families reach m = 69 > 67.
- Hence:
  - non-restricted splitter-free families do not all admit a deficit certificate: any
    Proposition-4/E certificate for them must have d = 8 = 2(a−1);
  - any counting deficit for non-restricted splitter-free families is at most 3 at (5,5);
  - restricted splitter-free families reach f exactly. The tight example at a = b has U = X.
- So idea (2), "splitter-free forces small", is false in the strong form. (These 45-families are
  covered by Corollary O1.)
- Mined certificates (D's `tri_*`, E's `propE_*`): the solvers did not minimise d, so the 2 073
  deficit certificates found are not informative beyond this.

**Idea (1)** (points missing Y_i are free for row i). In Proposition E this is the freedom to put
x ∉ A_j into Z_j. More generally, Z_j = φ⁻¹(L_j) for any b-space L_j ⊇ φT_j complementary to
φS_j (§6, remark).
- Taking Z_j = X\S_j for all j forces every point of ∪S_j to be a coloop of φ. That is the
  restricted / Theorem A_n situation [proved by hand: S_j is then a separator of the matroid of
  φ].
- So the idea cannot be applied uniformly. In the cores it is moot, because U = X leaves no
  ghosts, and Criterion P is its effective form.

**Idea (5)** (mixed |T_i| ∈ {1,2}): not pursued.

## 6. Remarks (proved by hand)

- *Proposition E, intrinsic form.* For each j, choose any b-subspace L_j ⊇ φ(T_j) with
  L_j ∩ span φ(S_j) = 0. The effective test set is Z_j = {x : φx ∈ L_j}, and Z_j∩A_j = T_j holds
  automatically.
- *The augmented family.* For |X| = n+1 and U = X, the family (A_i, B_i + r_i) is a valid
  **restricted** family of type (a, b+1). Intersections only grow, and ↓𝒯 is a down-set. So
  m ≤ f(a, b+1) by Theorem R; the gap to f(a,b) is exactly f(a−1, b+1). Not sharp, but it shows
  the n+1 case is "restricted plus one marked point per item".

## 7. Sharpest open statements

1. **Cores** [open]. The conjecture is equivalent to m ≤ f for cores (§2).
   - In all data the cores are certified: Criterion P (odd |X| = n+1), E-PM (PM type), and
     Proposition E (the rest, sampled).
2. **Conjecture P** [open, purely combinatorial]. Proving it settles every odd ground set of
   size n+1 (with Corollary O1).
3. **Even |X| = n+1, 𝒯 ⊇ PM** [open]. A Pfaffian form of Criterion P is needed. D's matching
   conjecture is the 𝒯 = PM case.
4. **The excess-2/3 cores** [open]. There are 171 (118 with U = X, 53 with non-U points), all
   small (m ≤ 30).

## Files (`compute/calbet/f/`)

- **Shared helpers:** `fcommon.py` (loaders for every set, helpers).
- **Reductions:**
  - `xsplit.py`: Lemma XS moves and the splitter recursion;
  - `shrink.py`, `shrinkx.py`: Lemma SD, conservative and exact SAT;
  - `reduce.py`: the full bound-level reducer with core extraction.
- **U = X at |X| = n+1:**
  - `critP.py`: Criterion P, CP-SAT plus independent check;
  - `critP_e2e.py`: end-to-end meet-matrix check;
  - `freeedge.py`: the order-free corollary and U*;
  - `critP_even.py`: generic Criterion P for even |X|.
- **Other cores:** `certify_cores.py` (Proposition E / E-PM).
- **Rank tables:** `lowrankB.py` (B(n,k,d); `logs/lowrankB.json`).
- **Logs** (`logs/`, JSON lines, relative names only):
  - `reduce_small`, `reduce_hard`, `reduce_np1pm_full`;
  - `critP_small`, `critP_full`, `critP_even`;
  - `certify_cores`;
  - `shrink*`, `xsplit_small`.
