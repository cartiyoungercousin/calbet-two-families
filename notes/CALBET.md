# Calbet's "two families" conjecture (|A_i ∩ B_i| = 2)

Outcome: **PARTIAL**.

- Proved:
  - the restricted ground set case (Theorem R, a new char-2 exterior-algebra proof);
  - a = 4 on every ground set (Theorem 4);
  - every family with ∪T_k ⊆ A_i∪B_i for all i (Theorem U).
- The general case a ≥ 5 is reduced to a single rank statement, Lemma N, which is still open.

## Phase 0: status and exact statement

- Sources:
  - Leader-60 open problem list, arXiv 2310.18163 (27 Oct 2023), Problem 3, Conjecture 3.2.
  - "Problems from BCC30", arXiv 2409.07216 (11 Sep 2024), Section 30.4. Same text.
  - Calbet, arXiv 2302.13389 (Feb 2023; EJC 31(4) P68, 2024). Its Definition 11 / Problem 2 is the general version, and it states no conjecture.
- Citations of 2302.13389 (Semantic Scholar, checked Nov 2026): 2310.18163, 2409.07216, 2512.23121 (TSP / tropical circuits, unrelated) and 2604.27334 (skew Bollobás partial ground set, Fang–Feng–Wang; it does not touch this conjecture).
- Web and arXiv searches turned up no proof or counterexample. **OPEN as of Nov 2026** [unverified beyond these searches].
- Exact statement:
  - Hypothesis: b ≥ a ≥ 2, |A_i| = a, |B_i| = b, |A_i∩B_i| = 2, and A_i∩B_j ⊄ A_k∩B_k for all i, j, k ∈ I with i ≠ j.
  - **Here k ranges over all of I, including k = i and k = j.**
  - Bound: |I| ≤ f(a,b) = Σ_{c=2}^{a} 2^{c-2} C(a+b-2c, a-c).
- The brief's wording ("distinct i, j, k") is a weaker hypothesis, and under it the bound is FALSE. At a = b = 2, take A_i = B_i = the edges of a triangle: this gives |I| = 3 > f = 1. Check this with `check.py` using `distinct_k_only`.
- Known cases: a = 3 (the case k = i gives Bollobás for (A_i\T_i, B_i), so |I| ≤ C(a+b-2, a-2) = f), and ground set of size a+b-2 (claimed by Calbet, no proof published).
- The tightness example from the source passes the independent checker for 2 ≤ a ≤ 6 and a ≤ b ≤ 8 [computed exact].

## Useful identities [proved by hand]

Write n = a+b-2, k = a-2 and T_i = A_i∩B_i.

- (I1) f(a,b) = C(n-2, k) + 2 f(a-1, b-1), with f(2, ·) = 1.
- (I2) f(a,b) = g(n,k) := Σ_{j≥0} (-1)^j C(n, k-2j). Proof: g satisfies the same recursion, because C(n,m) = C(n-2,m) + 2C(n-2,m-1) + C(n-2,m-2) makes the outer terms telescope to C(n-2,k).
- Hence C(n, a-2) - f(a,b) = g(n, a-4). This gap is 0 for a = 3, exactly 1 for a = 4 (for every b), and n for a = 5.

## Theorem R: the restricted ground set case [proved by hand; independent of Calbet's unpublished proof]

Statement: if all the sets lie in an n-set X, then |I| ≤ f(a,b).

1. **Reformulation.** Since |A_i∪B_i| = n, B_i = X \ S_i where S_i = A_i \ T_i (|S_i| = k). So A_i∩B_j = A_i \ S_j, which has at least 2 elements. Condition 2 is therefore equivalent to: for i ≠ j, if S_j ⊆ A_i then A_i \ S_j ∉ 𝒯 := {T_l}. (The case k = i forces the S_i to be distinct.)
2. **The algebra.** Let R = GF(2)[x_v : v∈X]/(x_v²). This is the exterior algebra over GF(2), and it is commutative. Put q = Σ_{P∈𝒯} x^P (a sum over the distinct 2-sets). In characteristic 2, q² = Σ_P (x^P)² = 0.
3. **Identity submatrix.** Let D_q : R_k → R_{k+2} be multiplication by q. The entry of D_q at (row A_i, column S_j) is [S_j ⊆ A_i and A_i\S_j ∈ 𝒯]. This equals δ_ij, so it is an identity submatrix and |I| ≤ rank D_q.
4. **Lemma R.** For every ω ∈ Λ²(K^n) with char K = 2, rank(ω∧ : Λ^k → Λ^{k+2}) ≤ g(n,k).
   - Let ω_gen have independent indeterminate coefficients. Specialising a matrix can only lower its rank.
   - ω_gen² = 0 implies r_k + r_{k-2} ≤ C(n,k).
   - The source's tightness example for the parameters (a-2, b+2) is valid; this was hand-checked case by case over the blocks. By step 3 it gives r_{k-2}(ω_gen) ≥ g(n, k-2).
   - Hence r_k(ω_gen) ≤ C(n,k) - g(n,k-2) = g(n,k), and every specialisation inherits this bound. The cases a ≤ 3 are trivial.
5. **Sanity [computed exact]:** all 2^15 graphs on 6 vertices (k = 2) have max rank 14 = g (`rank_all_graphs.py`). Random graphs up to (n,k) = (10,4) never exceed g, and K_n attains it, which matches Wilson's mod-2 rank of W_{k,k+2} (`rank_dg.py`).

## Theorem 4: a = 4 for any ground set [proved by hand, using the classical equality case of Bollobás]

- By the case k = i, (A_i\T_i, B_i) is a Bollobás system of type (2, b), so |I| ≤ C(b+2, 2) = f(4,b) + 1.
- At equality, uniqueness in Bollobás's theorem (stated in the source itself) puts everything in a (b+2)-set, which is the restricted case. Theorem R then gives a contradiction.
- A direct contradiction is also available. For any pair P, take Q = T_P. Then A_P∩B_Q = P, so P is not in 𝒯. Taking P ∈ 𝒯 is absurd.
- **So the conjecture holds for a = 4 and all b ≥ 4.**

## Phase 1 data: CP-SAT over all (A,B) items on [N]; every optimum independently re-checked

| a | b | N | max \|I\| | f | status |
|---|---|---|---|---|---|
| 3 | 3 | 4, 5, 6 | 4 | 4 | OPTIMAL [solver only] |
| 3 | 4 | 5 | 5 | 5 | OPTIMAL |
| 4 | 4 | 6, 7 | 14 | 14 | OPTIMAL (N = 6 restricted) |
| 4 | 5 | 7 | 20 | 20 | OPTIMAL (restricted) |
| 4 | 6 | 8 | 27 | 27 | OPTIMAL (restricted) |
| 5 | 5 | 8 | 48 | 48 | OPTIMAL (restricted) |
| 5 | 6 | 9 | 75 | 75 | OPTIMAL (restricted) |

- The restricted upper bounds are now certified by Theorem R, and the constructions are checked by `check.py`.
- Item-based CP-SAT does not scale to general N (at (4,4,8) it used more than 7 GB of memory, so it was stopped).
- `memsat.py`, a membership-variable SAT search, does not even find the known 48 at (5,5,8) within 200 s. The general-N counterexample hunt has been handed to the computational agent.
- Random maximal valid families are small: 4–7 at (4,4,8) and 10–18 at (5,5,9,10), using `greedy.py`. Near-extremal non-restricted families were grown from the extremal example minus r pairs, for example 43 at (5,5,9) and 69 at (5,6,10). None exceeded f.

## General ground set, a ≥ 5: reductions and the algebraic route

Notation: S_i = A_i\T_i, C_i = B_i\T_i, U = ∪T_k, Y_i = A_i∪B_i (|Y_i| = n). K is an infinite field of char 2.

- **(G0) Down-set form [proved by hand].** Condition 2 ⇔ A_i∩B_j ∉ 𝒵 := ↓{T_k} for i ≠ j. So a cross intersection that violates condition 2 is ∅, a point of U, or an edge of 𝒯.
- **(G1) Merge lemma [proved by hand].** Identifying two elements x, y ∉ U that never lie in a common Y_i keeps all sizes and T's. Cross intersections only gain or rename non-U elements, so the family stays valid. Hence WLOG every two non-U elements co-occur in some Y_i.
- **(G2) Projection [proved by hand].** A generic φ : K^X → K^n maps a valid family to subspaces with A_i+B_i = V, dim T_i = 2, and "A_i+B_j = V ⇒ A_i∩B_j ∉ 𝒯" (|A_i∩B_j| ≥ 2 keeps the intersection; ≤ 1 gives a generic plane).
- **(G3) Theorem R in Grassmann–Cayley form [proved by hand].**
  - For any φ and any 2-form F ∈ Λ²V*, let M_ij := F(φ(A_i) ∨ φ(B_j)) (the meet, in Λ²V). Equivalently, M_ij = ι_F(φA_i) ∧ φ(B_j). In char 2 this is
    `Σ_{Q⊆A_i, |Q|=2} F(φQ)·det φ((A_i\Q) ∪ B_j)`.
  - Then **rank M ≤ g(n, a-2)**. Reason: ι_F : Λ^a → Λ^{a-2} is the transpose of F∧ on Λ^{a-2}V*, so Lemma R applies.
  - A second form, M'_ij = ω∧φ(S_i)∧φ(C_j), has the same bound.
- **(G4) Diagonal mechanism [proved by hand].**
  - The terms of M_ij with Q ∈ 𝒯 vanish for i ≠ j, *exactly* by condition 2: (A_i\Q)∩B_j ≠ ∅ makes the determinant 0.
  - On the diagonal only Q = T_i survives, giving M_ii = det φ(Y_i)·F(φT_i).
  - The only cross terms left come from "bad pairs": Q ⊆ A_i, Q ∉ 𝒯, Q ⊇ A_i∩B_j. Such a Q is either a cross 2-intersection, or it contains a non-U point w with A_i∩B_j = {w}.
  - In the restricted case, F = Σ_{P∈𝒯} e_P* kills them all (this recovers Theorem R).

**Theorem U (new general case) [proved by hand].** If U ⊆ A_i ∪ B_i for every i, then |I| ≤ f(a,b). The ground set is otherwise arbitrary.

- Let G be the Tutte matrix of 𝒯 with generic weights (alternating, supported on 𝒯). Then rank G ≤ |U| ≤ n.
- Every row of G outside U is 0, so the rows indexed by Y_i ⊇ U span the whole row space.
- Write G = Ψᵀ J Ψ (Ψ of full row rank 2s), and put Φ = [Ψ; Ω] with Ω generic and F = J ⊕ 0. Then every Φ_{Y_i} is invertible and F(φu, φv) = G_uv.
- G vanishes on all bad pairs, since they lie outside 𝒯. So by (G4), M is diagonal and nonsingular, and (G3) gives the bound.
- This contains Theorem R.

**Finishing lemma (Lemma N).** For every valid family, the matrix M of (G3) is nonsingular for generic (φ, F). Equivalently, it is nonsingular for some (φ, F).

- Lemma N ⇒ the conjecture, by (G3).
- Lemma N holds for restricted families, and under the hypothesis of Theorem U (by G4).
- The condition "nonsingular for some (φ, F)" is exactly what generic rank tests, since specialisation can only lower rank.

**Attempts at Lemma N, and where each one fails.**

1. **Diagonalising specialisation.**
   - Find a Gram matrix G_uv = F(φu, φv) with three properties: G = 0 on bad pairs; G ≠ 0 on each T_i; rank G ≤ n with rank G[Y_i,·] = rank G for every i. Then M is diagonal.
   - G = Tutte matrix of 𝒯 works in the restricted case.
   - In general the rank condition fails, for example when some T_k misses Y_i.
   - A random search over supports between 𝒯 and the non-bad pairs (`gtest.py`) found no such G for 18 of the 30 random maximal (4,4,8) families [heuristic].
2. **Fold to a restricted family.**
   - Map π : X → [n], rainbow on every Y_i, with a valid image. This would reduce everything to Theorem R.
   - It is FALSE in general. `fold.py` returns UNSAT (no folding) for 116 of the 120 non-restricted random maximal families: (4,4,8) 28/30, (4,4,9) 29/30, (4,5,8) 19/20, (5,5,9) 20/20, (5,5,10) 20/20 [computed exact, SAT].
3. **Projected q = Σ_P λ_P φ(P), (S,C) form.** A cross term (i,j,P) needs S_i, P, C_j pairwise disjoint, S_i∩T_j ≠ ∅ and T_i∩C_j ≠ ∅; condition 2 does not stop it. Two-cycles i→j→i occur, so there is no triangular order. Block-induction on T-classes stalls on a degenerate pencil (the lowest coefficient of det(N_1+tE) can vanish).
4. **LYM / induction on |X|.** The deletions are: x ∉ A_i (remove x from B_i), x ∉ B_i (remove x from A_i), x ∈ T_i (remove from both, giving the link and a |T| = 1 class, whose restricted bound C(a+b-2, a-1) follows the same way [proved by hand]). The weights fail to balance: at (5,5), 3/20 + 3/20 < 16/48.

5. **Non-U points in the radical of F (`gtest2.py`).**
   - This kills every bad pair of type "contains w ∉ U". The rest reduces to a symplectic orthogonal representation p : U → K^{2s} with ω(p_x, p_y) = 0 on U-cross pairs, ≠ 0 on T-edges, and p(Y_i∩U) spanning for each i.
   - For s = 1 this is a 2-colouring-type condition, and it would give the far stronger bound C(n-2, a-2). So the method needs s ≈ a-1 and |Y_i∩U| ≥ 2s, which often fails: 6/30 found at (4,4,8) [heuristic].
6. **Stability of the k = i Bollobás system.**
   - The idea: non-restricted ⇒ small, then use Theorem R.
   - It fails. The max non-restricted Bollobás (s,t) systems on s+t+1 points have deficit only 1–3: (1,3) 3/4, (2,2) 5/6, (2,3) 8/10, (2,4) 13/15, (3,3) 17/20, (3,4) 32/35, (2,5) 19/21, (3,5) **53/56 > f(5,5) = 48** [computed, solver only, `bollo_nr.py`].
   - So the T-conditions (k ∉ {i,j}) are essential.
7. **Determinant identity [proved by hand].**
   - For F(ξ) = ξ∧η with η = ∧H, H ⊕ T_k = V: M_ij = det[[φA_i, φH, 0], [φA_i, 0, φB_j]] (2n×2n, by Laplace expansion).
   - This is ≠ 0 iff ⟨A_i⟩ ∩ ⟨H⟩ ∩ ⟨B_j⟩ = 0.
   - Allowing any η ∈ Λ^{n-2}V, M is diagonal iff no τ_i lies in the span of the cross meet planes. This holds for the identity projection on restricted families, but fails for generic φ (the cross planes span Λ²V).

**Evidence for Lemma N [computed, solver only; random GF(2^16) data].**

- `meettest.py`: rank M = |I| for all 250 valid families tested: random-greedy maximal and near-extremal ones at (4,4) N = 7–9, (4,5) N = 8–9, (5,5) N = 9–10, (5,6) N = 10. They include non-restricted families of size 43/48 and 69/75. `sctest.py` (M') gives the same result.
- **Control (important).** `weaktest.py`: families satisfying condition 2 only for k ∈ {i, j}, which are *invalid*, are also full rank when |I| ≤ g. So full rank below g is generic, and this evidence is **weak**. Lemma N has real content only for families close to g.

## Adversarial re-check (done by hand, line by line)

- **Theorem R, step 3:** the entry (A_i, S_j) is #{P ∈ 𝒯 : P ⊔ S_j = A_i} mod 2, which is 0 or 1. For i ≠ j, an entry 1 would mean A_i\S_j = A_i∩B_j ∈ 𝒯 (restricted: B_j = X\S_j), which violates condition 2.
- **Lemma R:** ω² = 0 (2-forms commute; cross terms appear twice). Rank is lower semicontinuous and invariant under field extension. The (a-2, b+2) example is valid when a-2 ≤ b+2 (checked by hand on the blocks). I2 needs b ≥ a, which is the hypothesis of the conjecture.
- **(G3):** ⟨ι_F α, θ⟩ = ⟨α, F∧θ⟩, and signs vanish in char 2. Numerically, random non-valid families reach rank exactly g and never exceed it (14 at (4,4), 48 at (5,5)).
- **Theorem 4:** the only external input is uniqueness of equality in Bollobás's theorem [cited: Bollobás 1965, also stated in the source].
- **Theorem U:** the Gram realisation and rank condition were re-derived. The Q ∈ 𝒯 cross terms vanish exactly by condition 2.

## What would finish the problem

- Prove **Lemma N**: for every valid family on any ground set, det[F(φA_i ∨ φB_j)] ≢ 0 over a char-2 field.
- A natural route: find (φ, F) with F∘φ zero on bad pairs, nonzero on T's, and det φ(Y_i) ≠ 0. Theorem U is the case where the Tutte matrix of 𝒯 already works.
- In general, (φ, F) must use non-𝒯 support or a non-diagonal (triangular) M, because attempt 1 fails.
- Disproof route: a counterexample must have a singular M for all (φ, F), so it must be "Lemma-N-degenerate". That is a useful filter for the computational hunt.

Files (compute/calbet/): check.py (independent checker and example), model.py (CP-SAT), rank_dg.py and rank_all_graphs.py (Lemma R), meettest/sctest/gtest/fold/weaktest.py (Lemma N experiments), greedy.py and gen_families.py (family generators), memsat.py, gf.py (GF(2^16)); outputs are in logs/ and data/.
