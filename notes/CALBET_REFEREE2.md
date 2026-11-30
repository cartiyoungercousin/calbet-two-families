# Referee report, round 2: Calbet two-families conjecture (Proposition 4, CALBET_D, CALBET_E, CALBET_F)

This is an independent adversarial pass. Every proof was re-derived by hand. The checker in
`compute/calbet/referee2/` is new code: its own GF(2^16) arithmetic, exterior algebra, meet matrix,
symplectic factorisation, certificate search and exhaustive enumerator. It reads only the agents'
data files. Logs are in `compute/calbet/referee2/logs/` and use relative names only.

Notation as in CALBET_D/E. A "zero" from a random GF(2^16) evaluation was always re-drawn before
being reported.

## Verdicts

| # | item | verdict |
|---|---|---|
| 1 | Proposition 4 (external note) | **VERIFIED** (one wording fix on the role of characteristic 2) |
| 2 | Proposition E, (b♯), B-side variant, kernel form | **VERIFIED WITH FIXES** (the kernel form needs d = rank G) |
| 3a | (P1), Theorem A_n, Ghost Lemma, A-only fold | **VERIFIED** |
| 3b | Theorem A (recursive certificate) | **GAP**: rule (i) needs \|A_i\| ≤ N. Coverage counts are overstated |
| 4 | Splitter factorisation det M = det M(𝓕₁)·det M(𝓕₂) | **VERIFIED** |
| 5 | Perfect-matching Tutte construction (Theorem E-PM) | **VERIFIED** |
| 6 | Refutation of N1, repair N1⁺, Proposition Q, Corollary D2 | **VERIFIED** (Q⁺ only sketched) |
| 7 | Splitter deletion argument (bound level) | **VERIFIED** (with a short proof of the b = a case) |
| 8 | Merge reduction | **VERIFIED** |
| 9 | F: Lemma SD, Lemma XS, reduction to cores | **VERIFIED WITH FIXES** (wording only) |

No statement was found FALSE. The one substantive defect is 3b.

---

## 1. Proposition 4 — VERIFIED

**Set-up.** V = W ⊕ F^{n−d}, φ = (φ̄, ρ) with ρ indeterminate, and F = the pullback of ω. Work
over F(ρ), which is still infinite of characteristic 2.

**Off-diagonal entries.**
- In M_ij = Σ_Q F(φQ)·det φ((A_i\Q) ∪ B_j), a term with (A_i\Q) ∩ B_j ≠ ∅ has a repeated vector,
  so it is identically 0. Hence only Q ⊇ W := A_i∩B_j survive.
- **(c) covers every surviving term, for every arc size.**
  - |W| ≥ 3: no term survives.
  - |W| = 2: Q = W is forced.
  - |W| = 1, W = {y}: the a−1 pairs {y,z} with z ∈ A_i−y all appear in (c).
  - |W| = 0: excluded by validity, since ∅ ∈ ↓𝒯.
- So M_ij ≡ 0 for j ≺ i.
- *Control* (`t1_prop4.py`). Imposing only Q = W on backward singleton arcs leaves nonzero
  backward entries in 99 of the 101 families tested (6/6 random, 6/8 stored, 87/87 hard). So
  "all Q ⊇ W" is genuinely needed, and the statement does include it.

**Diagonal.**
- Q = T_i is forced, so M_ii = ω(φ̄T_i)·det φ(Y_i).
- Laplace along the d rows of φ̄ gives det φ(Y_i) = Σ_J det φ̄(J)·det ρ(Y_i\J).
- Distinct J use distinct column sets of independent indeterminates, so their monomial supports
  are disjoint. Hence det φ(Y_i) ≢ 0 iff some det φ̄(J) ≠ 0, which is exactly (b).
- Signs are irrelevant here. Computed: 0 mismatches between "det φ(Y_i) ≠ 0" and "φ̄(Y_i) spans",
  over every item of 1 107 certified families.

**Remark 5.** No T-pair is ever among the Q's of (c): a T-pair Q ⊇ W would make W ⊆ T_k.
Computed: 0 violations over 5 random orders on each of 1 107 families.

**Rank bound.**
- rank M ≤ rank(ι_F : Λ^a → Λ^{a−2}) holds by (G3) in any characteristic.
- ≤ g(n, a−2) is Lemma R (char 2). It applies over F(ρ) because any 2-form is a specialisation of
  the generic one.
- The referee-1 range condition n ≥ 2k−2 holds, since n − 2(a−2) + 2 = b−a+6 > 0.
- I2 converts g(n, a−2) to f(a,b).

**Hidden uses of characteristic 2.**
- There are exactly two:
  - the sign-free meet formula (G3) — harmless, because the triangularity argument is
    term-by-term and the diagonal is a single term;
  - Lemma R — essential (referee 1 showed it fails in characteristic 10007).
- "Alternating" must mean ω(v,v) = 0, not merely symmetric; the note uses ω alternating.
- **Wording fix.** Remark 5 says "characteristic 2 enters only through the rank bound", and §5 says
  Question 10 "does not use characteristic 2". The conditions (a)–(c) are characteristic-free in
  form, but Question 10 must be posed **over a field of characteristic 2**:
  - a representation over a field of another characteristic yields no bound;
  - solvability of (a)–(c) can in principle depend on the characteristic.

**Other checks.**
- Remark 7 (Gram form) is correct. rank G ≤ n follows from rank G[X,Y_i] ≤ |Y_i| = n.
- WLOG ω nondegenerate holds by passing to W / rad ω: (a)–(c) survive, and (b) survives the
  quotient.
- **Example 9** (`t1b_example9.py`):
  - the family is valid and its six arcs are as stated;
  - no diagonal representation was found for d = 2, 4 (the hand argument is correct);
  - the order 1 ≺ 2 ≺ 0 requires exactly {3,4}, {1,4}, {2,4}, and d = 4 works end to end.

**End to end.** My own solver (order + sequential placement in a symplectic F^d + ghosts) feeds
the meet matrix built from φ = (φ̄, ρ). Result: 0 failures of "(a)(b)(c) ⇒ M triangular with
nonzero diagonal" on:

| set | families certified |
|---|---|
| stored | 327 |
| D's hard | 480 |
| random | 300 |
| exhaustive (§10) | about 112 500 |

Every certified family had rank M = m.

## 2. Proposition E — VERIFIED WITH FIXES

**Proof re-derived.**
- (E2) makes span φS_j ⊕ span φZ_j direct, so rank φ(Z_j) ≤ b. Hence L_j exists with
  dim L_j = b and L_j ⊕ span φS_j = V.
- A term Q of c_i ∧ λ_j with (A_i\Q) ∩ Z_j ≠ ∅ dies, because φx ∈ L_j.
- For j ≺ i, (E3) kills the remaining terms. The diagonal is the single term T_j.
- The proof never uses validity. Validity only keeps (E1) and (E3) compatible: an arc with
  A_i∩Z_j ∈ ↓𝒯 must be forward.

**(b♯) equivalence.**
- For generic ρ, rank φ(Z) = min(|Z|, r̄(Z) + n − d).
- The two-case derivation is right, using r̄_Y ≤ r̄_B + a−2 and r̄_Y ≤ d.
- Computed: 0/400 mismatches of (E2) ⇔ (b♯), and 0/800 failures of the rank formula, on
  deliberately low-rank φ̄. 18 cases used only the second alternative.

**B-side variant.**
- Grassmann–Cayley (A-side expansion = B-side expansion in char 2) agrees on 300/300 random
  configurations, including shared vectors.
- *Direct test* (`t2b_bside.py`). F was built with F(φR) = 0 for all W ⊆ R ⊆ B_j. Then
  c_i ∧ φ(B_j) = 0 in 300/300 cases, including 149 where the A-side condition fails.

**End to end** (free test sets Z_j, and mixed A/B sides). Over 220 + 220 random families, 251
certificates were found: 31 with free Z, 24 of them using Z_j ≠ B_j; and 220 with mixed sides.
Every one had P triangular, a nonzero diagonal and c-rank = m. There were 0 failures.

**Fix (kernel form of (b)).** "φ̄(Y_i) spans W iff ker G projects onto F^{X\Y_i}" is true only
when φ̄ is a full-rank factor (d = rank G, ω nondegenerate, φ̄(X) spanning W).
- Counterexample otherwise: φ̄ = 0 with d > 0 gives ker G = F^X, but φ̄(Y_i) does not span W.
- §4 uses the kernel form only for a symplectic factor, so nothing downstream is affected.

## 3. A-systems

### 3a. (P1), Theorem A_n, Ghost Lemma, fold — VERIFIED

**(P1).**
- The proof is correct.
- It also forces the S_j to be distinct: S_j = S_k ⊆ A_k would give A_k\S_j = T_k ∈ 𝒯. This is
  needed for the identity submatrix of A_n and is implicit in the note.
- Inheritance under ghost deletion and restriction is correct. In a branch either all items
  contain x or none does.

**Theorem A_n.**
- The coordinate construction gives the identity submatrix on the columns e_{S_j}.
- Computed on 370 random valid families with |∪A_i| ≤ n and B's on up to 4 extra points:
  - identity submatrix 370/370;
  - c-rank = m 370/370;
  - m ≤ f 370/370.
- It also holds on 300 random (P1) A-systems without validity: 0 dependent.

**Ghost Lemma.**
- The leading-component argument is correct:
  - c_i = φ(R_i) ∧ ι_F φ(A′_i);
  - the γ-parts land in the summands with R′ ⊋ R_i;
  - take R minimal among {R_i : λ_i ≠ 0}.
- Computed on 1 500 random A-systems with **no validity** (|Γ| = 1–3): the hypothesis held 673
  times and the conclusion never failed.
- Tightness Σ_r C(|Γ|,r)·g(n−|Γ|, a−2−r) = g(n,a−2) follows from Pascal on the alternating sum.

**A-only fold.**
- The proof is correct. Injectivity on A_i makes the coefficient of e_{πS_j} exactly bad(i,j),
  and acyclicity also forces the π(S_j) to be distinct.
- Computed: 8 953 acyclic random folds on stored families; c-rank = m in all of them.

### 3b. Theorem A (recursive certificate) — GAP

**Location.** CALBET_E §2, the definition of "certified": rule (i), "it has at most one item".

**The defect.**
- An item with |A_i| > N has φ(A_i) = 0 in F^N, so c_i = 0. A single such item is **not**
  c-independent.
- The Ghost Lemma's hypothesis fails at such a node.
- Such nodes do arise. On the x ∉ A_i branch |A_i| stays fixed while N drops.

**Minimal counterexample to the rule as stated** (`t3c_minimal.py`).
- The A-system {(012, 01), (013, 01)} in dimension N = 3 satisfies (P1).
- Ghosting x = 2 gives the leaves {(01, 01)} in dimension 2, which is fine, and {(013, 01)} in
  dimension 2, which is oversized but "certified" by (i).
- But the true c-rank is 1 < 2, since Λ³F³ is one-dimensional.

**Effect on the data** (`t3b_recount.py`).
- My recursion with the unguarded rule (i) **reproduces E's (i)(ii)(iv) counts exactly**:
  - 113/256 stored non-restricted;
  - 2 927/3 200 hard.
- With the guard (|A_i| ≤ N) the counts drop:
  - 101/256 stored (the 12 lost families are listed in `logs/t3b_recount_stored.json`);
  - 2 711/3 200 hard (216 lost).
- In the unguarded certificates, 76 (stored) and 260 (hard, 320-family sample) internal nodes have
  c-rank below their size.
- Every node of every guarded certificate was re-checked by a direct generic c-rank computation:
  0 failures over 722 stored and 3 863 hard nodes.
- The families themselves are still c-independent at the top: this is a gap in the proofs, not a
  counterexample.

**Fix.**
- Rule (i) should read "no item, or one item with |A_i| ≤ N".
- E's recursion code (`e/arec.py`, `arec2.py`) returns True for any node with ≤ 1 item.
- **E's "+fold" column (212 stored, 3 190 hard, 346 stress) must be recomputed with the guard.**
  So must every downstream sentence calling these certificates "proofs": E Outcome item 2 and §7.1
  "closed recursion in Theorem A".
- Lower bounds that are proofs now: (i)(ii)(iv) give 101 stored and 2 711 hard.

**Not a fix to the leaf rule (ii).** pc(G) ≤ dim without re-testing (P1) is fine for valid
families, because (P1) is inherited.

**P1-obstruction data** (`e/data/p1_dependent_*.json`) is confirmed:
- (P1) holds, every point is a T-point, and |∪A| = N+1;
- c-rank = g < m: 5 < 6, 14 < 20, 20 < 27.

## 4. Splitter factorisation — VERIFIED

**Validity of 𝓕₁, 𝓕₂.**
- x ∉ U and x ∈ Y_i put x in exactly one of S_i and C_i, so |𝓕₁| + |𝓕₂| = m.
- In 𝓕₁ (x ∈ S_j), (A_i−x)∩B_j = A_i∩B_j. In 𝓕₂ (x ∈ C_i), A_i∩(B_j−x) = A_i∩B_j.
- The T-sets are subsets of 𝒯, so ↓𝒯₁, ↓𝒯₂ ⊆ ↓𝒯. **Validity is inherited.**
- Diagonals stay T_i, so the types are (a−1, b) and (a, b−1).

**Blocks.**
- x ∈ A_i∩B_j forces x ∈ Q, and φx ∈ rad F, which gives the zero block.
- The diagonal blocks are the meet matrices in V/⟨φx⟩ with the induced F. That form is again
  generic.

**Computed** (`t4_split_merge.py`; 80 stored + 150 generated splitter families, plus about 58 900
exhaustive ones):
- validity of both parts holds in every case;
- the zero block is exactly 0;
- the diagonal blocks equal M(𝓕₁) and M(𝓕₂) entrywise;
- det M = det M(𝓕₁)·det M(𝓕₂);
- 0 failures.

**Transposition** (needed for type (a, a−1)) is valid: the meet is symmetric by the B-side
identity of item 2. E's Lemma N induction correctly has base a = 2 or b = 2, as F also notes.

## 5. Perfect-matching Tutte construction — VERIFIED

**Proof re-derived.**
- 𝒯 ∪ μ is a union of even alternating cycles of length ≥ 4.
- On a cycle the kernel recursion has two free seeds. Closure in characteristic 2 is exactly the
  balance condition Π_𝒯 = Π_μ, so the kernel is 2-dimensional with full support and
  rank = 2s − 2.
- Hence d = 2t − 2c ≤ n − 1.
- (a) holds by the weights. For (c): backward labels are neither in 𝒯 (validity) nor in μ
  (topological order), and every arc is a pair arc because U = X.
- (b) follows from the kernel form, correctly applied to the symplectic factor.

**Computed** (`t5_pm.py`; 280 of D's perfect-matching families sampled across all 7 types, plus
the 4 N1 counterexamples):
- every family has a good disjoint μ;
- rank G = 2t − 2c, kernel support is full and ΨᵀJΨ = G in all 284;
- end to end, (a)(b)(c) held and M was triangular with nonzero diagonal and full rank in 283/284
  on the first draw. The remaining family (`pm_4_7.jsonl#2304`) was an unlucky ρ: 10/10 fresh
  draws pass (`t5b_recheck.py`).
- *Control.* Without balancing, rank G = 2t > n in 30/30 cases, so balancing is necessary.

**Exception `pm_no_disjoint_mu.json`** (exhaustive):
- 60 perfect matchings are disjoint from 𝒯, and none is good;
- 104 matchings are ≠ 𝒯 overall, and 24 of them are good (matching E's count);
- my own solver certifies it (d = 6, end to end).

## 6. N1 refutation, N1⁺, Proposition Q, Corollary D2 — VERIFIED

**N1 is false as stated** (`t6_n1.py cex`). For all four families:
- each is valid, with |X| = n+1 and 𝒯 a perfect matching;
- the zero block {v ∈ A_i} × {v ∈ B_j} is 0 entrywise, for every x;
- the excess |R| + |C| − m matches the stored lists and the closed formula
  #{v ∈ T_i} − #{Y_i = X−v}, positive for every x;
- rank N_{X−x} < m for every x;
- generic M has full rank.

The Frobenius–König argument is correct. On 69 further perfect-matching families every K ⊆ X fails
(0 exceptions).

**N1⁺.**
- K = X − P + (one dummy) is a specialisation of generic (φ, F), so N1⁺ ⇒ Lemma N.
- In the four counterexamples **every** T-pair P works. A dummy K works for 69/69 sampled
  perfect-matching families.

**Proposition Q.**
- Steps 1–5 were re-derived:
  - cycles lie in I_x;
  - off-arc entries vanish;
  - (N_K)_ij = q_{w_ij}·p_{r_ij} inside I_x;
  - v_i ∉ Z_x by validity;
  - specialising λ_c = 0 on classes meeting Z_x affects only the separate factor det N[I_x].
- Computed on 175 of D's |X| = n+1, U = X families, with 1 145 (family, x) pairs satisfying the
  hypothesis:
  - 0 off-support entries;
  - 0 failures of the entry formula (16 108 entries);
  - 0 cases of v ∈ Z_x;
  - 0 zero specialised block determinants;
  - 0 zero det N_K.
- Q⁺ ("fake" pairs) was only checked analytically. It is fine provided the fake pairs are
  {v, s} with v a T-neighbour of x; the note leaves v unspecified.

**Corollary D2.**
- Ghosts are φ̄ = 0, U-points are generic in F², and U-labelled arcs are put forward.
- Backward arcs then contain a ghost, so (c) holds. (a) and (b) hold generically.
- rank ι_F = C(n−2, a−2) for a form of rank 2.
- Computed:
  - 735 (seed 8) and 725 (seed 9) random/stored/D families satisfy the hypothesis, with 0 bound
    violations (the maximum ratio m / C(n−2,a−2) is exactly 1);
  - the d = 2 certificate passes end to end in all of them;
  - the single seed-8 failure was a random degenerate placement and does not recur.
- Exhaustively, D2's bound is never violated (9 708 families satisfying the hypothesis,
  §10).

## 7. Splitter deletion bound — VERIFIED

**Validity and |I| = |𝓕₁| + |𝓕₂|.** As in item 4. Transposing 𝓕₂ when b = a preserves validity.

**Arithmetic, b > a.** Apply Pascal termwise in f(a,b) = Σ_c 2^{c−2}·C(a+b−2c, a−c):
- C(a+b−2c, a−c) = C(a+b−1−2c, a−1−c) + C(a+b−1−2c, a−c) for c ≤ a−1;
- at c = a both sides are 1, because b−1 ≥ a.

Hence f(a−1,b) + f(a,b−1) = f(a,b). Equivalently, g(n,k) = g(n−1,k) + g(n−1,k−1).

**Arithmetic, b = a.** The bound for 𝓕₂ is f(a−1,a), and **f(a,a) = 2f(a−1,a) + 2^{a−2}**.
- *My proof.* C(2a−2c, a−c) = 2C(2a−2c−1, a−c−1) for c < a, and the c = a term is 2^{a−2}.
- This agrees with F's recursion D(a) = 2D(a−1), D(3) = 2.
- So the inequality is strict exactly when b = a.

**Edge cases.**
- a = 2 or a = 3: 𝓕₁ is empty or of type (2, b), with bound 1.
- b = 2: 𝓕₂ is empty.

**Computed.**
- Identity checked for 2 ≤ a ≤ 40, a ≤ b ≤ 45: equality in all 936 cases with b > a, strict in all
  39 cases with b = a, and 0 violations.
- Pascal for g checked for n < 60.

## 8. Merge reduction — VERIFIED

**Argument.** x, y ∉ U never share a Y_i. Then:
- every set contains at most one of them, so sizes are unchanged;
- z cannot enter any A_i∩B_i, so T_i and U are unchanged.

For i ≠ j, the new intersection is the renamed old one, which contains neither x nor y, or it is
that set plus z.
- In the first case it is the old intersection, so it is not inside any T_k.
- In the second it contains z ∉ U, and ↓𝒯 consists of subsets of U.

So "A_i∩B_j ⊄ T_k for all k" survives. Distinctness of items follows from validity, since
A′_i = A′_j would give A′_i∩B′_j = T_j. The meet matrix of the merged family is the
specialisation φx = φy of the original.

**Computed.**
- 69 merges: 0 failures of validity, sizes, T-sets, the intersection rule, distinctness and the
  specialisation identity.
- *Controls.*
  - Merging a U-point with a non-U point broke validity in 22/178 cases.
  - Merging two co-occurring non-U points broke the type or validity in 354/354 cases.
  - So both hypotheses are needed.

## 9. Agent F: Lemma SD, Lemma XS, cores — VERIFIED WITH FIXES (wording)

**Lemma SD.**
- Given the assumed validity of 𝓕₁ and 𝓕₂ (each against its own down-set, which is the correct
  requirement), the types are (a−1, b) and (a, b−1), and |I₁| + |I₂| = m.
- Item 7's arithmetic then gives m ≤ f. For b = a it gives m ≤ f(a,a) − 2^{a−2}.
- Distinct items are automatic from validity.
- Computed (`t8_reductions.py`): 228 random decompositions found, with 0 type, size or bound
  anomalies.

**Lemma XS.** The case analysis of a new pair (A^new_i, B^new_j) is exhaustive:
- neither set moved: original pair;
- A moved, x ∉ B_j: admissibility;
- A moved, x ∈ B_j: contains x;
- symmetrically for B moved;
- both moved: contains x.

T_j is kept because x ∉ B_j and R∩B_j = ∅. So x becomes a splitter with 𝒯 unchanged.
- Computed: 601 families with all of I₀ admissible, and 1 803 random move-sets applied: all valid,
  T unchanged, x a splitter.
- *Control.* Replacing one move with a non-admissible one breaks validity in 558/601 cases.
- **Fix.** State R ⊆ X \ (B_j ∪ {x}). x ∉ R is needed for |A′_j| = a. It is implicit in the note
  and in my test.

**Reduction to cores.**
- The induction on a+b is sound. The leaves are:
  - m ≤ 1;
  - a ≤ 4 (a = 3 Bollobás, b+1 = f(3,b); a = 4 Theorem 4);
  - R;
  - O1;
  - U, whose hypothesis is U ⊆ Y_i for all i, as in `reduce.py`.
- Merge, split, SD and XS are bound-level steps.
- **Fixes.**
  - "The conjecture is equivalent to the bound on cores": the converse direction is trivial
    (cores are valid families), so "equivalent" holds but carries no extra content.
  - The core definition should say that the leaf tests are re-applied *after* merging. Merging
    can make a family restricted or O1. F's code does this (`reduce_` re-tests `leaf` after
    `merge_all`).
- Spot-check of F's 13 hard cores: all valid, a ≥ 5, not restricted / O1 / U, no splitter, no
  mergeable pair.

## 10. Exhaustive small families (`t7_exh.py`)

Every valid family containing a fixed item (S_N is transitive on items, so every isomorphism
class occurs) was enumerated up to size f+1.

| (a,b,N) | families | tested | over f | Lemma N zero | Prop 4 found / e2e fail | D2 hyp / viol | A_n hyp / fail | recursion nodes fail | splitter fams / fail |
|---|---|---|---|---|---|---|---|---|---|
| (3,3,5) | 18 | all | 0 | 0 | 17 / 0 | 12 / 0 | 12 / 0 | 0 | 11 / 0 |
| (3,3,6) | 25 | all | 0 | 0 | 24 / 0 | 19 / 0 | 12 / 0 | 0 | 18 / 0 |
| (3,3,7) | 33 | all | 0 | 0 | 32 / 0 | 27 / 0 | 12 / 0 | 0 | 26 / 0 |
| (3,4,6) | 682 | all | 0 | 0 | 681 / 0 | 227 / 0 | 464 / 0 | 0 | 381 / 0 |
| (3,4,7) | 1 401 | all | 0 | 0 | 1 400 / 0 | 508 / 0 | 822 / 0 | 0 | 802 / 0 |
| (3,5,7) | 51 068 | all | 0 | 0 | 51 067 / 0 | 7 472 / 0 | 34 717 / 0 | 0 | 32 347 / 0 |
| (4,4,6) | 839 028 (complete) | 35 567 | 0 | 0 | 35 566 / 0 | 1 125 / 0 | 35 567 / 0 | 0 | 16 458 / 0 |
| (4,4,7) | ≥ 701 594 (enumeration capped at 90 s) | 23 745 | 0 | 0 | 23 744 / 0 | 318 / 0 | 15 783 / 0 | 0 | 8 832 / 0 |

Notes on the table:
- "Prop 4 found" excludes the single m = 1 family in each row.
- My own Proposition 4 search found a certificate for **every** exhaustive family with m ≥ 2.
  That is independent evidence for Question 10 on these types. It is not a proof.
- The (4,4,6) enumeration is complete and finds no family of size 15 = f + 1, which is an
  exhaustive check of Theorem R there.
- The tested subsets in the (4,4,·) rows are the first ones in DFS order.

## Computation summary (`compute/calbet/referee2/`)

| file | what it does |
|---|---|
| `gf.py` | GF(2^16), vectorised rank / det / nullspace (self-test) |
| `rlib.py` | families, literal validity (all k), exterior algebra, c-vectors, meet matrix (cross-checked against the literal Σ_Q det formula), symplectic factorisation, loaders |
| `smoke.py` | meet-matrix cross-check, generic rank on stored families |
| `cert.py` | own Proposition 4 / E search and end-to-end verifier |
| `t1_prop4.py`, `t1b_example9.py` | item 1 |
| `t2_propE.py`, `t2b_bside.py` | item 2 |
| `t3_asys.py`, `t3b_recount.py`, `t3c_minimal.py` | item 3 (incl. the rule-(i) gap) |
| `t4_split_merge.py` | items 4, 7, 8 |
| `t5_pm.py`, `t5b_recheck.py` | item 5 |
| `t6_n1.py` | item 6 (`cex`, `pmN1`, `propQ`, `D2`) |
| `t7_exh.py` | exhaustive small families |
| `t8_reductions.py` | item 9 |

Every determinant claimed zero was redrawn. A nonzero evaluation proves ≢ 0; a repeated zero is
only evidence, except where a structural proof is given (the zero block).
