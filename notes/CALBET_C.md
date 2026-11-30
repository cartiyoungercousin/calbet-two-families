# Calbet two-families conjecture: third attack (fresh eyes on Lemma N)

Notation as in CALBET.md: n = a+b−2, k = a−2, S_i = A_i\T_i, C_i = B_i\T_i, Y_i = A_i∪B_i,
𝒯 = {T_k} (distinct pairs), U = ∪T_k, g(n,k) = Σ_j (−1)^j C(n,k−2j) = f(a,b). Code: `compute/calbet/c/`.

**Outcome: OPEN (exact obstruction).** There is no proof and no counterexample. New results:

- a proved sufficient condition (Theorem C1) that strictly contains Theorem R. It covers 149 of the
  225 stored non-restricted valid families that Theorem U does not cover.
- the subspace analogue is false, with unbounded families (Prop. S). So any proof has to use that
  the points are in general position.
- a lower-rank form of the algebraic criterion, and the exact algebraic form of the recursion (I1).
- a proof that the meet-form matrix M cannot fail the way M' does (Prop. M). So Lemma N in its meet
  form is the remaining target.
- Round 4 (§9):
  - **Theorem O3** (proved): a class-weight certificate that allows cyclic K-digraphs;
  - every stored a = 5 family, including the hardest, now has a proof certificate;
  - extremal-K and orientation-pairing are shown not to suffice;
  - N1 remains OPEN at the ψ (bracket) level.
- Round 3 (§8):
  - **Theorem O′** (new general case, proved): if some n-set K satisfies the T-condition (a) and
    D_K is acyclic, the bound holds;
  - **Corollary:** the conjecture holds on every ground set of size n+1 with U ≠ X;
  - with C1 and the SCC blocks, 240 of the 249 stored non-restricted families are proved;
  - the precise remaining "tie-break lemma" N1 was checked on all 249.
- Round 2 (§7):
  - the unique-leading-term route certifies Lemma N on all 231 test families [computed], but
    only with family-specific weightings;
  - proved: the restricted case by a unique monomial, and the reduction to strongly connected
    supports;
  - no uniform order was found.

## 1. Literature (approach 1)

- **Calbet, arXiv 2302.13389.** The conjecture is the case (a,b,2,0) of Definition 11 / Problem 2
  (C_i = T_i, d = 0). It is stated there in skew form (i < j, with |A_i ∩ ∪_{k<i} A_k| ≤ a). The
  paper's Theorem 6 and Theorem 8 are Füredi-type threshold results. Section 7 recalls Frankl
  (Thm 7), Lovász (Thm 10) and Füredi (Thms 11, 12), and gives no argument for Problem 2.
- **Füredi's threshold theorem is (G3) with a decomposable F** [proved by hand].
  - Füredi's proof puts the points in general position in K^n and intersects with a generic
    W of codimension 2. It uses the matrix (φA_i ∩ W) ∧ (φB_j ∩ W) ∈ Λ^{n−2}W ≅ K.
  - This equals F(φA_i ∨ φB_j) with F = ∧W ∈ Λ^{n−2}V ≅ Λ²V*, which is the matrix M of (G3)
    for a rank-2 form F.
  - For F of rank 2m, the bound is rank(F∧ on Λ^{a−2}V*). This is C(n−2,a−2) when m = 1
    (Füredi), and it equals g(n,a−2) exactly when m ≥ a−1 (table in §4).
  - So the conjecture sits between Füredi (|A_i∩B_j| ≥ 3, rank-2 F) and Lemma R (F of rank
    ≥ 2(a−1)). The extra freedom of a high-rank F has to pay for cross intersections of size
    ≤ 2 that are not in 𝒯.
- **Frankl 1982, Lovász 1977, Kalai 1984, Scott–Wilmer (1907.06019), 2603.02698, Fang–Feng–Wang
  (2604.27334).** Each concerns disjoint pairs (or weights, or a t-intersecting first family). None
  of them has a condition |A_i∩B_i| = t together with a condition indexed by k, so nothing closer
  exists. Searched Nov 2026; no proof or disproof of the conjecture found [unverified beyond searches].

## 2. Two negative facts

**Prop. S (the subspace analogue is false, unboundedly)** [proved by hand; `subspace_cex.py` checks m = 10, 20 over GF(10007)].

- Setup: a = b = 3 and V = K^4. Take hyperplanes H_1..H_m whose normals are in general position
  (any 3 independent), and let σ be a fixed-point-free involution.
- Put A_i = H_i, B_i = H_σ(i) and T_i = A_i∩B_i (dimension 2).
- For i ≠ j:
  - if σ(j) = i, then A_i∩B_j = H_i, of dimension 3;
  - otherwise A_i∩B_j = H_i∩H_σ(j), which equals some T_k only if {i,σ(j)} = {k,σ(k)}. That
    forces σ(i) = σ(j), so i = j.
- Hence A_i∩B_j ⊄ T_k for all i ≠ j and all k, A_i + B_j = V, and |I| = m is unbounded (f = 4).
- Consequence: the projected conditions (G2) cannot imply the bound. A proof of Lemma N must use
  that cross intersections of size 0 or 1 come from points in general position, not merely that
  the cross meet planes are different from the T-planes.

**Prop. M′ (the (S,C) form is dead; the second agent found it, CALBET_DATA §4).**

- The family `b/data/cyc_a4_b4_N8_m3_L3.json` has a 3-cycle σ with S_i ∪ C_σ(i) ranging over the
  same multiset of (n−2)-sets as S_i ∪ C_i.
- So for ANY 2-form ω (not only ω spanned by 𝒯), det⟨ω∧φS_i, φC_j⟩ = 2·(product) = 0 in char 2.
  Checked with `sctest.py`: mode T and mode gen both give rank 2 out of 3.
- So no test matrix whose (i,j) entry depends only on S_i ∪ C_j can prove the conjecture.

**Prop. M (why the meet form escapes this)** [proved by hand].

- In M_ij = F(φA_i ∨ φB_j), the diagonal plane is φ(T_i).
- A cross meet plane equals span φ(T_k) only if T_k ⊆ A_i ∩ B_j, which validity forbids.
  - When |A_i∩B_j| = 2, the plane is φ(A_i∩B_j) with A_i∩B_j ∉ 𝒯.
  - When |A_i∩B_j| ≤ 1, generic φ gives φ(T_k) ⊆ span φA_i only if T_k ⊆ A_i, and likewise for B_j.
- So the identity term Π_i F(φT_i)·det φ(Y_i) is the only term of det M with that multiset of
  planes. An identical-term cancellation like M′'s is impossible.
- det M ≡ 0 could only come from a char-2 linear dependency among distinct products of linear
  forms F ↦ F(m), such as (ℓ+ℓ′)² = ℓ² + ℓ′².
- Data: M has full rank on all three cyc families, and on 50 new families from a SAT search that
  forces every cross entry of M to be generically nonzero (|A_i∩B_j| ≤ 2 for all i ≠ j; `mdense.py`,
  (4,4,9) m = 5 and (5,5,9) m = 4) [computed, random GF(2^16)].

## 3. New sufficient conditions

**Theorem C1** [proved by hand, re-derived line by line].

- Setup: let D be the digraph on I with i → j (i ≠ j) iff S_i∩C_j = ∅ and some P ∈ 𝒯 is disjoint
  from S_i ∪ C_j.
- Claim: if D is acyclic, then |I| ≤ f(a,b). Validity is not used beyond |T_i| = 2 and b ≥ a.
- Proof:
  1. Set ω = Σ_{P∈𝒯} λ_P φ(P) ∈ Λ²V, with φ generic and the λ_P independent indeterminates, in char 2.
  2. M′_ij = ω∧φ(S_i)∧φ(C_j) = Σ_P λ_P [S_i, P, C_j pairwise disjoint] det φ(S_i∪P∪C_j). A
     repeated vector kills a term.
  3. So M′_ij ≡ 0 unless i = j or i → j. A topological order makes M′ triangular.
  4. M′_ii contains the term λ_{T_i} det φ(Y_i) ≠ 0. Other classes carry other indeterminates, so
     M′_ii ≢ 0 and det M′ = Π_i M′_ii ≢ 0.
  5. M′ = Γᵀ D_ω Σ factors through ω∧ : Λ^kV → Λ^{k+2}V, so |I| = rank M′ ≤ g(n,k) by Lemma R.
     Then (I2) gives g(n,k) = f(a,b).
- Contains Theorem R: for a restricted valid family, D = ∅. A move i → j forces
  P = X\(S_i∪C_j) = A_j\S_i = A_j∩B_i ∈ 𝒯, which violates validity for the pair (j,i).
- Coverage (`classes.py`) on the 225 stored non-restricted valid families:

  | Theorem U | C1 | families |
  |---|---|---|
  | no | yes | 149 |
  | yes | yes | 2 |
  | no | no | 74 |

**Theorem C2 (unique-monomial certificate)** [proved by hand].

- Write det M′ as a sum over realisations (σ, (P_i)), where each (i, σ(i), P_i) is a move.
- If some label-count vector has exactly one realisation, its coefficient is a single product of
  maximal minors. That is nonzero, so the bound holds.
- C1 is the special case σ = id. The independent DFS checker `certify.py` certifies 296 of the
  299 stored families. The 3 failures are exactly the cyc families.
- "Any class order works" (Lemma Q) is false: 2-cycles i ⇄ j that reuse the same label defeat
  some orders (`ordertest.py`).

**Theorem U*** [proved by hand, immediate from the proof of Theorem U].

- Theorem U only needs, for every i, that the rows Y_i∩U of the generic Tutte matrix of 𝒯 span
  its row space. That is weaker than U ⊆ Y_i.

## 4. Reformulations

**(B\*) Low-rank form.**

- Statement [proved by hand]: |I| ≤ g(n,k) whenever there are φ, ω ∈ Λ²V and θ_j ∈ ker(ω∧ : Λ^bV → Λ^{b+2}V) with
  - rank ω ≥ 2(a−3), and
  - det⟨φS_i, θ_j⟩ ≠ 0.
- Proof:
  1. A relation Σ c_i φS_i ∈ ωΛ^{k−2} pairs to 0 with every θ_j, so c = 0.
  2. Then dim Λ^k/ωΛ^{k−2} = C(n,k) − r_{k−2}(ω) = g(n,k).
  3. Step 2 holds because, for ω of rank 2m, the complex (Λ, ω∧) is exact in degrees < m, so
     r_j(ω) = g(n,j) iff m ≥ j+1.
- Checked over GF(2) for n ≤ 11, j ≤ 4 (`lowrank.py`). For example, at n = 10, j = 2 the ranks
  for m = 1..5 are 28, 40, 44, 44, 44, and g = 44.
- Lemma N only needs the s_i to be independent modulo the ideal (ω). Only for rank ω ≥ 2(a−1)
  does this coincide with the M′-type test (then ker = ωΛ^{b−2}).
- For lower rank, ker(ω∧) is strictly larger. For example, for ω = φ(P_1)+φ(P_2) it contains
  φ(B) for every B meeting both P_1 and P_2. This freedom is unused so far.

**Hyperbolic splitting = algebraic (I1)** [proved by hand].

- For ω = e_x e_y + ω′, with ω′ ∈ Λ²V′ and V = ⟨e_x, e_y⟩ ⊕ V′, in char 2:
  Λ(V)/(ω) ≅ Λ(V′) ⊕ e_x·Λ(V′)/(ω′) ⊕ e_y·Λ(V′)/(ω′), using e_x e_y ≡ ω′.
- The relations are e_x ω′ ≡ 0 and e_y ω′ ≡ 0, and nothing else.
- In degree k this gives dimensions C(n−2,k) + 2g(n−2,k−1), which is exactly (I1).
- With φ(x) = e_x, φ(y) = e_y and φ(V\{x,y}) ⊂ V′, item i lands in one block:
  - Λ^kV′ if x, y ∉ S_i;
  - e_x·(S_i−x) if x ∈ S_i, y ∉ S_i;
  - e_y·(S_i−y) symmetrically;
  - ω′·φ′(S_i−x−y) if x, y ∈ S_i.
- So Lemma N follows if each block is independent.
- **Obstruction:** only the types (TT), (SC) and (CS) (positions of x, y in S, T, C) are
  sub-families of the right shape: Bollobás (k, b−2) for TT, and valid (a−1, b−1) for SC and CS.
  Calbet's example uses only these three. Types with an outside point, and types SS, CC, ST and
  TS, are not, and the 0-block then sits in dimension n−2 < |S|+|B|.

**Folds and merges for M** [proved by hand].

- Specialising φ(x) = φ(y), for x, y never together in one Y_i, turns M into the M of the merged
  family. Validity of the merged family is not needed, only det M ≠ 0.
- In particular, for a rainbow fold π (injective on every Y_i), M(φ_0, F) is the matrix with
  entries F_{πA_i ∩ πB_j} (independent variables, |∩| = 2).
- Computed (`foldrank.py`, `logs/foldrank.log`): the test set is 26 non-restricted families, the
  (4,4,8) `fams` and `greedy_s24` files plus the 3 cyc families.
  - Whenever a rainbow fold exists (11 of 26), the first fold already gives a nonsingular matrix.
  - For the other 15, including all cyc families, no rainbow fold exists: the co-occurrence graph
    is not n-colourable.
- So folds alone cannot prove the conjecture.

## 5. Counterexample hunt (approach 4)

- Other sessions' searches are still running (gsat (5,5,9) m = 48, 49), so they are not
  duplicated here.
- Greedy growth from the extremal example at (6,6,11) and (5,5,10) stays restricted: m = 165/166
  with all 10 points used. Nothing exceeds f.
- Prop. S shows that a counterexample would have to break genericity in a way point sets cannot.
- By Prop. M, a counterexample to Lemma N must cancel the unique identity product through char-2
  dependencies of products of linear forms. That is a strong filter for any future search.

## 6. Exact obstruction (what remains)

- **Lemma N (meet form)** is the single open step: det[F(φA_i ∨ φB_j)] ≢ 0 over char 2 for every
  valid family. A proof must:
  1. use the general position of points (Prop. S);
  2. not reduce to an (S∪C)-only test (Prop. M′);
  3. handle families with no rainbow fold, and the mixed position types of the splitting (§4).
- **The ruled-out ways det M could vanish:**
  - The identity term is never cancelled by an equal term (Prop. M).
  - Families covered by C1, C2 or U* are proved.
- **The only possible failure** is a char-2 linear dependency among distinct products Π F(m_{iσ(i)}).

## 7. Round 2: the unique-leading-term route for the meet form M

Route (from the coordinator): find a weighting of the generic parameters of (φ, F) such that the
product of the diagonal leading monomials is the strictly heaviest term over all permutations.
char 2 cannot cancel a unique monomial.

**Set-up** [proved by hand].

- A term of M_ij is F_rs·φ_r(u)φ_s(v)·Π_{z∈Z} φ_{β(z)}(z), where:
  - Q = {u,v} ⊆ A_i with Q ⊇ A_i∩B_j;
  - Z = (A_i\Q) ∪ B_j;
  - β : Z → [n] is a bijection.
- For each element x, the φ-degree of column x is the same in every permutation product:
  #{i : x ∈ A_i} + #{j : x ∈ B_j}.
- For generic real weights, let W_ij be the largest term weight of entry M_ij.
  - If the identity is the unique maximum-weight assignment for W, and each M_ii has a unique top
    monomial, then the leading form of det M is Π_i lead(M_ii) ≠ 0.
  - If an off-diagonal top monomial cancels, its true weight is lower, so using W is
    conservative.
- The test is `tropmeet.py` (assignment problems with scipy). `tropretry.py` re-runs it on
  listed families.

**Proved.**

- **(R′) Restricted case by a unique monomial.** If X = Y_i for all i, then G := ΦᵀFΦ runs
  over all alternating X×X matrices (Φ invertible). Its entries G_uv are therefore independent
  variables.
  - Here M_ij = det Φ · G_{A_i∩B_j}·[|A_i∩B_j| = 2], because |A_i∩B_j| ≥ 2 and Z = X is forced.
  - The monomial Π_i G_{T_i} is realised only by π = id. Any i with π(i) ≠ i contributes a pair
    A_i∩B_π(i) that is not in 𝒯.
  - So det M ≢ 0. In (φ, F) language: put φ|_X = I and weight the F_pq with pq ∈ 𝒯.
  - The same argument proves the skew restricted version (condition only for i < j).
- **(SCC) Reduction to strongly connected supports.** Let i → j iff |A_i∩B_j| ≤ 2 (the generic
  support of M). Then M is block-triangular over the strong components C, and
  det M = Π_C det M[C].
  - Every M[C] is the M of a valid sub-family (validity is hereditary).
  - Weightings may differ from block to block. So Lemma N reduces to valid families with
    strongly connected support.
- **C1 does not combine with M.** C1 is about the M′-support. For M, acyclic support means
  |A_i∩B_j| ≥ 3 for i < j, which is the skew Füredi case (bound C(n−2,a−2)) and adds nothing.

**Computed** (random floats; "UNIQUE" means strict separation of at least 10⁻⁷ at noise 10⁻²).

| weighting | families with a unique diagonal leading term |
|---|---|
| random weights on all of φ and F | 3 of 13 (`fams_a4_b4_N8` plus the 3 cyc families) |
| diagonal (Gröbner-type) term order c(r,x) = r·p(x) | 3 of 13 |
| the same with T-points lifted ("udiag") | 3 of 13 |
| core-fold (below), most frequent core, 2 trials | 186 of 207 |
| core-fold, random core, up to 80 trials | all 231 |

- **Core-fold weighting:** pick a core K = Y_{i0} and set φ|_K = identity (which is WLOG by
  GL(V)). Boost F_pq by H for pq ∈ 𝒯 inside K, and add generic noise everywhere else.
- **The 231 families:** all 207 stored ones, including the 3 cyc families, the 26 that fold
  badly and all a = 5 data, plus 24 new dense-support SAT families (`data/mdense_*.json`).
- **How hard it gets:** some families need many noise draws. The worst stored one is
  `greedy_a5_b5_N10_s14_e0` #0, with 1 success in 80; the dense SAT families need 6–15 in 60.
  The winning weighting depends on the family and on the noise, not only on the core
  (`tropcore.py`).

**Why the core-fold works where it works, and where a proof stalls** [proved by hand].

1. Fix the core: at the BIG level (home pairs φ_x(x), x ∈ K), every term of entry (i,j) gets
   exactly |A_i∩K| + |B_j∩K| home pairs, whatever Q is. So every permutation ties at this
   level; it only fixes coordinates.
2. Boost the T-pairs: at the H level, a diagonal entry is boosted iff T_i can be "seen" in K.
   A cross term with Q ⊆ K is never boosted, because Q ∈ 𝒯 with Q ⊇ A_i∩B_j would violate
   validity.
3. **The obstruction** is a cross term whose Q contains a point outside K. That point's
   φ-coordinates are free, so it can "pretend" to be a T-point and collect the boost.
4. **Ties:** these pretend boosts tie with the identity at the H level, so the decision falls to
   the coordinates of the points outside K. No family-independent rule for those was found.
5. **Penalties don't settle it:** with an extra weight L·[p ∈ U] on outside coordinates (taking
   U ⊆ K), cross terms with Q ∩ (K\U) ≠ ∅ lose L per such point. Cross terms with
   Q ⊆ U ∪ (X\K) survive, and their H-level ties remain.

**Verdict on the route.**

- Every one of the 231 test families has a valid unique-leading-term certificate for the meet
  form [computed].
- No uniform order exists among the natural candidates (random, diagonal Gröbner, T-lifted,
  fixed-core fold), and none has been found otherwise.
- So the route is **OPEN**. The precise missing piece is a rule ranking the coordinates of the
  points outside the core, so that pretend boosts lose.
- The strongest proved statements are unchanged: restricted case (now also by a unique
  monomial, R′), a ≤ 4, Theorem U/U*, Theorem C1, and the SCC reduction.

## 8. Round 3: tie-breaking. Theorem O, a new general case

**Mining the weightings** (`tropnest.py`, `tropmine.py`, 59 families with |X| = n+1).

- The noise-free nested weighting has three parts:
  - core K: φ|_K = I;
  - F boosted on the 𝒯-pairs inside K;
  - the single outside point x "pretends" to be σ(x), one level down.
- For every family, some core works for every σ.
- **Pattern:** every core whose outside point x is not a T-point works for every σ (39 of 39 such
  families). The H level alone already decides; σ and the ψ-scale are irrelevant.
- That pattern is what the following theorem proves.

**Theorem O** [proved by hand, re-derived line by line].

- Hypothesis: there is an n-set K ⊆ X with U ⊆ K such that the digraph D_K has no directed cycle,
  where i → j (i ≠ j) iff |A_i∩B_j| ≤ 2 and (A_i∩B_j) \ K ≠ ∅.
- Conclusion: det M ≢ 0 (meet form), hence |I| ≤ f(a,b).
- Proof:
  1. Specialise φ|_K = identity (K is a basis) and give the points y ∉ K generic vectors ψ(y).
     It suffices to show det M ≢ 0 as a polynomial in F (coordinates F_pq, p, q ∈ K) and ψ.
  2. By (G3), M_ij = Σ_{Q⊆A_i, |Q|=2, Q⊇A_i∩B_j} F(φQ)·det φ((A_i\Q) ∪ B_j). In particular
     M_ij = 0 if |A_i∩B_j| ≥ 3.
  3. Every term has exactly one F-variable. Grade by the number of 𝒯-variables, i.e. F_pq with
     {p,q} ∈ 𝒯; all lie inside K because U ⊆ K. Write M_ij = M_ij^(1) + M_ij^(0).
  4. The 𝒯-degree-m part of det M is Σ_π Π_i M^(1)_{iπ(i)}.
  5. Diagonal: Q = T_i ⊆ K, so F(φT_i) = F_{T_i}, and M_ii = M_ii^(1) = F_{T_i}·det φ(Y_i).
     Here det φ(Y_i) = ± det ψ[K\Y_i, Y_i\K] ≢ 0.
  6. Cross entries (i ≠ j), split by where Q lies:
     - **Q ⊆ K:** F(φQ) = F_Q with Q ∉ 𝒯, since Q ∈ 𝒯 and Q ⊇ A_i∩B_j would violate validity.
       So these terms contribute nothing to M^(1).
     - **Q = {y, v}, y ∉ K, v ∈ K:** the 𝒯-part of F(ψ(y), e_v) is
       Σ_{r : {r,v}∈𝒯} ψ_r(y)F_{rv}, which is nonzero only if v ∈ U. Then A_i∩B_j ⊆ {y,v} is
       neither ∅ nor {v} (both are invalid), so y ∈ A_i∩B_j.
     - **Q ⊆ X\K:** A_i∩B_j ⊆ Q is nonempty, so it contains a point outside K.
  7. Hence M^(1)_ij ≢ 0 (i ≠ j) implies i → j in D_K.
  8. A permutation π ≠ id with all M^(1)_{iπ(i)} ≢ 0 would contain a directed cycle of D_K. So the
     𝒯-degree-m part of det M is Π_i F_{T_i} det φ(Y_i) ≢ 0.
  9. Lemma R (via (G3)) then gives |I| ≤ g(n,a−2) = f(a,b).
- **Corollary O1 (ground sets of size n+1)** [proved by hand]. If |X| = n+1 and U ≠ X, the
  conjecture holds.
  - Take K = X − x with x ∉ U. An arc i → j needs x ∈ A_i∩B_j, and x ∉ U forces x ∈ S_i ∩ C_j.
  - So a vertex with an outgoing arc has x ∈ S, and a vertex with an incoming arc has x ∈ C.
  - No vertex has both, so D_K has no cycle.
- **With the SCC reduction**, Theorem O may be applied block by block. Each block's own U_C and
  its own K may be used, and restricted blocks or Theorem-U blocks also qualify.

**Theorem O′ (K need not contain U)** [proved by hand, same proof].

- Notation: K is any n-set, 𝒯_K = {P ∈ 𝒯 : P ⊆ K}, U_K = ∪𝒯_K. Grade by 𝒯_K-variables.
- Hypotheses:
  - (a) every T_i satisfies one of: T_i ⊆ K; T_i ∩ K = ∅ and 𝒯_K ≠ ∅; T_i ∩ K = {v} with
    v ∈ U_K;
  - (b) D_K is acyclic.
- Conclusion: det M ≢ 0, so |I| ≤ f.
- Proof, differences from Theorem O:
  - The diagonal top parts are F(φT_i)^{𝒯_K}·det φ(Y_i). These are nonzero polynomials by (a):
    - for T_i = {y,v}, the top part is Σ_{r: rv∈𝒯_K} ψ_r(y)F_{rv};
    - for T_i ⊆ X\K, it is Σ_{rs∈𝒯_K}(ψ_r(y)ψ_s(y′)+ψ_s(y)ψ_r(y′))F_{rs}.
  - In the cross analysis the outside point y may now lie in U. The singleton {y} is then also
    invalid, so the arc condition (A_i∩B_j) \ K ≠ ∅ is unchanged.
- **Coverage, combined with C1 and SCC blocks** (`coverage.py`, `uncovered.py`):

  | covered by | families |
  |---|---|
  | C1 and O′ | 163 |
  | O′ only | 72 |
  | C1 only | 5 |
  | neither | 9 |
  | total proved | 240 of 249 |

- The 9 uncovered families:
  - 7 dense SAT families at (4,4,9), which a = 4 already covers via Theorem 4;
  - `greedy_a4_b4_N8_s1_e0` #1;
  - the hardest a = 5 family, `greedy_a5_b5_N10_s14_e0` #0.

**Tie-break lemma (the precise remaining statement).**

- **Lemma N1 / tie-break lemma (conjecture, for an outside expert).** Every valid family has an
  n-set K ⊆ X such that det N_K ≢ 0 over GF(2)(λ, ψ). Here N_K is the m×m matrix with:
  - N_ij = Σ_{Q⊆A_i, |Q|=2, Q⊇A_i∩B_j} Λ_K(φQ)·det φ((A_i\Q) ∪ B_j);
  - φ(p) = e_p for p ∈ K, and φ(y) = ψ(y) ∈ GF(2)(ψ)^K generic for y ∉ K;
  - Λ_K = Σ_{P∈𝒯_K} λ_P e_P* (the 2-form supported on the T-pairs inside K).

  det N_K is the 𝒯_K-top part of the generic det M, so Lemma N1 ⇒ Lemma N ⇒ the conjecture.
  Theorems O and O′ are its acyclic cases. What is left is to show that the directed cycles of
  D_K (each arc carrying a point y ∈ (A_i∩B_j) \ K) cannot cancel the diagonal.
- **Evidence** [computed, GF(2^16), `lemmaN1.py`, `lemmaN1b.py`]: some K works for all 249
  stored non-restricted families. That includes the 9 not covered by O′ and C1, and all 81
  with |U| > n.
- Lemma N1 implies Lemma N, and Theorem O is exactly its acyclic case.
- Combinatorial content of N1:
  - In M^(1), the off-diagonal entries live on the arcs of D_K.
  - Entry (i,j) is Σ_{Q∋y} G^𝒯_Q·det φ((A_i\Q) ∪ B_j), where each arc carries an outside point
    y ∈ S_i∩C_j ∩ Q.
  - N1 asks that the cycles of D_K never cancel the diagonal product Π F_{T_i} det φ(Y_i).
- Test: `lemmaN1.py`, all K tried, GF(2^16); results are in the coverage note below.
- For |U| > n (which occurs, e.g. `fams_a4_b4_N8` #1, |U| = 7 > 6), the analogue uses F
  supported on 𝒯_K = {P ∈ 𝒯 : P ⊆ K} for an arbitrary n-set K. Then T-pairs with points outside
  K enter only through outside coordinates.

## 9. Round 4: attacking Lemma N1

**Theorem O3 (class-weight refinement of O′)** [proved by hand].

- Setting: as in Theorem O′, but choose any n-set K with 𝒯_K ≠ ∅ and any real weights w on the
  classes in 𝒯_K.
- Class sets (supersets of the true F-supports of the 𝒯_K-top parts):
  - L_ii = {T_i} if T_i ⊆ K; the classes containing v if T_i ∩ K = {v}; all of 𝒯_K if
    T_i ∩ K = ∅;
  - L_ij (i ≠ j) = the union, over Q ⊆ A_i with |Q| = 2, Q ⊇ A_i∩B_j and Q ⊄ K, of: the classes
    containing v when Q ∩ K = {v}; all of 𝒯_K when Q ∩ K = ∅;
  - Q ⊆ K contributes only non-𝒯 variables, by validity.
- Weights: W_ij = max_{c∈L_ij} w(c).
- Claim: if every L_ii ≠ ∅ and the identity is the unique maximum-weight assignment for W, then
  det M ≢ 0, so |I| ≤ f.
- Proof:
  1. Use the single weighting: weight −∞ on every F-variable outside 𝒯_K, and w(c) on F_c.
     Each term of M_ij carries exactly one F-variable.
  2. The w-top part of det M is Σ over the maximum-weight assignments π of Π (w-top parts). By
     uniqueness this is Π_i (w-top of M_ii).
  3. Each factor is nonzero. The coefficient of the top class c in M_ii is:
     - d(Y_i) if T_i = c;
     - ψ_r(y)·d(Y_i) if T_i = {y,v} and c = {r,v};
     - (ψ_r(y)ψ_s(y′)+ψ_s(y)ψ_r(y′))·d(Y_i) if T_i = {y,y′} ⊆ X\K and c = {r,s}.
  4. W only over-estimates off-diagonal weights, so the argument is conservative.
- O′ is the case where the arcs are acyclic (any w works there). With the SCC reduction, O3 is
  applied block by block (`thmO3.py`).
- A lexicographic variant (`thmO2.py`) uses 0/1 class weights recursively on the strong
  components of the refined arcs.

**Status of the 9 families left after O′ + C1:**

- O2 or O3 certifies 6 of them, including the hardest a = 5 family `greedy_a5_b5_N10_s14_e0` #0.
- **So every stored a = 5 family now has an explicit proof certificate:** C1, O′ or O3,
  combined over SCC blocks.
- The 3 still uncovered are dense SAT families at (4,4,9), m = 5 (`mdense_a4_b4_N9_m5` #1, #2, #3).
  The conjecture already holds there by Theorem 4.

**Why steps (b) and (c) of the plan fail** [proved or computed exactly].

- **(c) Extremal choice of K cannot reduce N1 to O′.** For those 9 families no n-set K at all
  satisfies O′'s hypotheses (exhaustive over K, `thmO.py`).
- **(b) Pairing cycle terms by orientation fails at the class level.** In `mdense_a4_b4_N9_m5` #1
  with K = X\{6,7,8}, the 𝒯_K-top block is {1,4}.
  - Diagonal: M_11 = ψ_1(6)F_{01}·d(Y_1) and M_44 = ψ_5(6)F_{35}·d(Y_4).
  - Both cross entries have F-support {F_01, F_35}, so the 2-cycle produces the SAME class
    monomial F_01F_35 as the diagonal.
  - A 2-cycle is its own reverse, so no pairing exists. Whether its coefficient cancels the
    diagonal one is a question about two explicit ψ-polynomials.
  - Diagonal: ψ_1(6)ψ_5(6)·det ψ[{1,3,5},{6,7,8}]·det ψ[{0,1,5},{6,7,8}].
  - Cycle: a sum of two products of 2×2 ψ-brackets times det ψ[{1,5},{6,7}]·det ψ[{1,5},{6,8}].
  - These are visibly different polynomials, and GF(2^16) evaluation confirms the block is
    nonsingular. Any general proof must therefore reach this third, ψ level. Plücker-type
    (bracket) identities decide it, not the T-class combinatorics.

**Verdict on N1:** OPEN.

- The classes of families proved via N1 are: Theorem O′ (acyclic K-digraph), Theorem O3
  (class-weight certificate), and their SCC-block combinations with C1, U and R.
- The precise remaining statement is N1 for families where every K leaves class-level ties.
  The smallest known instances are the three m = 5 families above. There the tie is a single
  2-cycle, and it is decided by an explicit ψ-bracket identity.

## 10. Round 5: the determinant level, and the final remaining lemma

**Exact results** (`block2.py`: symbolic over GF(2), with φ|_K = I, symbolic ψ, and F
supported on 𝒯_K).

- **The three families left after O3** (`mdense_a4_b4_N9_m5` #1–#3, a = b = 4, X = {0..8}) are
  settled exactly with K = X\{6,7,8}.
  - The top-part support admits exactly 2 permutations.
  - The top-part determinant mod 2 is nonzero, with 248 terms.
  - So Lemma N1 holds for every stored family. The certificates are O′/O3/C1 over SCC blocks,
    plus these 3 exact symbolic computations.
  - All 249 stored non-restricted families are therefore proved. This is not a proof of the
    general case.
- **Example E2, a surviving 2-cycle (family #1):**
  - Pairs (S | T | C): ({2,3}|{0,1}|{4,5}), ({4,7}|{0,6}|{2,8}), ({0,2}|{3,5}|{1,4}),
    ({2,4}|{7,8}|{0,3}), ({4,8}|{3,6}|{2,7}).
  - With K = X\{6,7,8}, 𝒯_K = {01, 35}, the only cyclic block is {1,4}.
  - Its diagonal and cross products have 30 and 62 terms; their sum mod 2 has 48 terms, so it
    is nonzero.
- **Families #2 and #3:** for this K, one diagonal top part is 0 (T_4 = {3,6} meets K in 3, and 3
  has no T_K-neighbour). The top part comes from 2 non-identity permutations only. So "the
  diagonal dominates" cannot be the mechanism for every K.
- **Example E1: the 2-cycle lemma is false.**
  - Family: `greedy_a4_b4_N8_s11_e0` #17, a = b = 4, n = 6. Its pairs (S | T | C) are
    ({1,4}|{2,6}|{5,7}), ({2,7}|{3,5}|{4,6}), ({4,5}|{2,3}|{1,7}), ({6,7}|{2,3}|{4,5}),
    ({2,5}|{1,6}|{4,7}).
  - Take K = X\{2}, where the outside point 2 IS a T-point. The block {0,2} has
    - N_00 = ψ_1ψ_3·F_16 and N_22 = ψ_5ψ_6·F_35;
    - N_02 = ψ_5ψ_6·F_16 and N_20 = ψ_1ψ_3·F_35;
    - (all ψ = ψ(2)).
  - Both products equal ψ_1ψ_3ψ_5ψ_6·F_16F_35, so the 2×2 minor vanishes identically in char 2,
    and so does the whole top part.
  - So N1 genuinely needs the right K. For this family, K = X\{4} works (4 ∉ U, Corollary O1).
- **Broad test** (`twocycle.py`, 563 2-cycles over all K in the small families): 425 have a
  nonzero diagonal and a nonzero minor, 137 have a zero diagonal and a nonzero minor, and 1 has
  a zero minor (exactly E1).

**On the suggested tools.**

- **Moment-curve or total positivity choices** prove non-vanishing over ℝ, not mod 2. The
  method is intrinsically char 2: Lemma R's rank is g only in char 2, and both the M′ failure and
  E1 are char-2 cancellations. So these choices cannot settle N1.
- **A Plücker/Laplace single-determinant form** of diag − cross was not found. In E1 the
  difference is identically 0, so no such identity can hold without using the choice of K.

**The final remaining lemma** (for experts; everything else in the chain is proved).

- **Lemma N1.** Data:
  - (A_i,B_i)_{i∈I} is a valid family on X, with |A_i| = a, |B_i| = b, |A_i∩B_i| = 2, and
    A_i∩B_j ⊄ A_k∩B_k for all i ≠ j and all k;
  - n = a+b−2.

  Claim: there is an n-set K ⊆ X such that the m×m matrix N_K over GF(2)[F_c (c ∈ 𝒯_K),
  ψ_r(y) (r ∈ K, y ∈ X\K)] has nonzero determinant, where
  - N_K(i,j) = Σ_{Q⊆A_i, |Q|=2, Q⊇A_i∩B_j} Λ(φq₁, φq₂)·det φ((A_i\Q) ∪ B_j);
  - φ(p) = e_p for p ∈ K and φ(y) = ψ(y) for y ∉ K;
  - Λ(u,v) = Σ_{c={r,s}∈𝒯_K} F_c (u_r v_s + u_s v_r).
- **Chain of reductions:**
  1. N1 implies det M ≢ 0, because det N_K is the 𝒯_K-top part of the generic meet determinant.
  2. That gives rank ≥ |I|, by (G3).
  3. Lemma R gives |I| ≤ g(n,a−2) = f(a,b).
- **Known cases of N1, each with a proof:**
  - O′ (acyclic K-digraph);
  - O3 (a class-weight certificate);
  - Theorem U/U* and restricted blocks, combined over strongly connected blocks;
  - |X| = n+1 with U ≠ X.
- **Smallest open-pattern instances** (proved here only by exact computation): E2 and families
  #2, #3. E1 shows that the choice of K is essential.
- **Sharper form (conjecture, checked on the 169 stored families with |U| ≤ n):** when |U| ≤ n,
  the n-set K in N1 can be taken to contain U. Theorem O is the acyclic case of this form.

## Files (`compute/calbet/c/`)

- Round 5: `block2.py` (exact GF(2) block and determinant), `twocycle.py`
  (logs: `logs/twocycle.log`).
- Round 4: `thmO2.py` (lexicographic), `thmO3.py` (class weights).
- Round 3: `tropnest.py`, `tropmine.py`, `thmO.py`, `coverage.py`, `lemmaN1.py`.
  Logs are `logs/tropmine.log` and `logs/lemmaN1.log`.
- Round 2: `tropmeet.py`, `tropretry.py`, `tropsearch.py`, `tropcore.py`, `tropdom.py`.
  Logs are `logs/trop_*`, `logs/hard*.txt` and `logs/mdense2_*`.

- `subspace_cex.py`: Prop. S.
- `lowrank.py`: (B\*) table.
- `monotest.py`, `uniqmono.py`, `ordertest.py` and `certify.py`: C2 tests. `certify.py` is an
  independent DFS checker with no solver.
- `classes.py`: coverage of U and C1.
- `mdense.py`: dense-support search against M.
- `foldrank.py`: weak fold test.
- `proptest.py`, `showcross.py` and `enum_real.py`: diagnostics.
- Logs are in `logs/` (JSON lines, no paths). New families are in `data/`.
