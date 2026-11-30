# Calbet two-families conjecture: ground sets of size n+1 with U = X (agent G)

Notation as in CALBET.md and CALBET_C–F.md: n = a+b−2, T_i = A_i∩B_i, S_i = A_i\T_i,
C_i = B_i\T_i, Y_i = A_i∪B_i, 𝒯 = {T_k} (the **T-graph** on X), U = ∪𝒯,
↓𝒯 = {∅} ∪ {{u} : u ∈ U} ∪ 𝒯. Validity: A_i∩B_j ∉ ↓𝒯 for i ≠ j.

Throughout, |X| = n+1 and U = X, so Y_i = X − r_i for a unique point r_i, and R = {r_i}.

- An **arc** is (i,j), i ≠ j, with |A_i∩B_j| = 2. Its label is W_ij = A_i∩B_j, and r_ij is the
  unique point of X\(A_i∪B_j).
- For x ∈ X: I_x = {i : x ∈ T_i}, and the **cross points** are
  Z_x = {w : A_i∩B_j = {x,w}, i ≠ j ∈ I_x}.

K is an infinite field of characteristic 2. Code and logs are in `compute/calbet/g/`. Random
tests are over GF(2^16); end-to-end checks use the referee's own field and meet matrix.

## Outcome: **PROVED odd case** — and more: every |X| = n+1, U = X family whose T-graph is not a perfect matching

1. **Theorem Q♯** (§2) [proved by hand]. Let |X| = n+1, U = X, and suppose some connected
   component of 𝒯 has at least 3 vertices. Then the generic meet matrix M is nonsingular. So
   Lemma N holds for the family, and m ≤ f(a,b).
   - When |X| is odd, 𝒯 cannot be a perfect matching. So this proves **every odd |X| = n+1,
     U = X family**.
   - With Corollary O1 (U ≠ X), it settles **every ground set of odd size n+1**.
   - It also proves every even family whose T-graph is not a perfect matching. That is all the
     even cores of CALBET_F except the 3 653 perfect-matching (PM) ones.
   - The proof is a short strengthening of D's Proposition Q (referee-verified). Neither
     Conjecture P nor any order search is needed.
2. **Theorem C (cycle criterion)** (§3) [proved by hand]. For any |X| = n+1, U = X family, take a
   set E of non-T pairs such that:
   - every T-edge lies on a cycle of 𝒯 ∪ E, and
   - the arcs labelled by E form an acyclic digraph.

   Then m ≤ f. This contains E's Theorem E-PM (take E = a disjoint perfect matching).
3. **Perfect-matching T-graphs** (§4).
   - **Proved**: if some non-T pair labels no arc (Theorem Q♯⁺).
   - **Open**: the **saturated** PM families, where 𝒯 is a perfect matching and every non-T pair
     labels some arc.
     - Every saturated family in the data has a perfect matching μ disjoint from 𝒯 with acyclic
       μ-labelled arcs, so Theorem C certifies it: 3 384 / 3 384 stored, plus the adversarial
       ones (4 634 / 4 634, §6).
     - Saturation is typical for a ≥ 5: 3 197 of the 3 655 stored PM families at
       (5,6), (5,8), (6,7) are saturated.
     - The a = 4 saturated families are covered at the bound level by Theorem 4.
4. **Theorem P6** (coordinator's request, §5) is **verified**. It removes almost nothing from the
   U = X cores: 0 / 3 653 PM cores and 3 / 10 829 non-PM cores have a split T-pair.
5. No counterexample, and no failure of any proved certificate on any family.

Pre-registered outcome: **"PROVED odd case"**. In fact everything except 𝒯 = perfect matching is
proved; the saturated PM case is **OPEN (sharpest)**, see §7.

---

## 1. The n+1 formula

**Lemma 1** [proved by hand; computed check]. Let |X| = n+1, U = X, and let the family be valid.
Let φ : K^X → K^n be surjective with kernel ⟨v⟩, let F be a 2-form on K^n, and let
G(u,w) := F(φu, φw). Then the meet matrix M_ij = F(φA_i ∨ φB_j) of (G3) is, up to a nonzero global
constant c:

- M_ij = G(W_ij)·v(r_ij) for an arc (i,j);
- M_ij = 0 if i ≠ j and |A_i∩B_j| ≥ 3;
- M_ii = G(T_i)·v(r_i).

Conversely, every pair (G, v) with G alternating on K^X, v ≠ 0 and Gv = 0 arises from some (φ, F).
So **Lemma N for this family is: det[G(W_ij) v(r_ij)] ≢ 0 on {(G,v) : Gv = 0}**, and any (G, v) with
Gv = 0, v ≠ 0 and det M ≠ 0 gives m ≤ rank ι_F ≤ g(n, a−2) = f (by (G3) and Lemma R, refereed).

*Proof.*
1. *Every off-diagonal pair has |A_i∩B_j| ≥ 2.*
   - |A_i∩B_j| ≥ a + b − (n+1) = 1 for every i, j.
   - For i ≠ j, a singleton intersection is a U-point, hence lies in ↓𝒯. So validity gives
     |A_i∩B_j| ≥ 2.
2. *The terms of M_ij.* They are Q ⊆ A_i, |Q| = 2, Q ⊇ A_i∩B_j, each with coefficient
   F(φQ)·det φ((A_i\Q)∪B_j) (CALBET.md (G3)–(G4)).
   - If |A_i∩B_j| ≥ 3, no Q qualifies.
   - If |A_i∩B_j| = 2, then Q = W_ij and (A_i\W)∪B_j = X − r_ij.
   - On the diagonal, Q = T_i and Y_i = X − r_i.
3. *The minors.* For φ an n×(n+1) matrix with kernel ⟨v⟩, the maximal minors satisfy
   det φ(X − r) = c·v(r) (Cramer; signs are irrelevant in characteristic 2).
4. *Converse.* Gv = 0 and G alternating give G(v,·) = 0. So G descends to a 2-form F on
   K^X/⟨v⟩ ≅ K^n, with φ the quotient map.
5. *An explicit (φ, F)*, as used in `e2e.py`. Pick u₀ with v(u₀) ≠ 0. Put φ(e_u) = e_u for
   u ≠ u₀, φ(e_{u₀}) = Σ_{u≠u₀} (v_u/v_{u₀}) e_u, and F(e_u,e_w) = G(u,w) on X − u₀. Then
   F(φu₀, φw) = G(u₀,w), using Gv = 0. ∎

*Check* (`check_formula.py`): for random (φ, F), the referee's `rmat.Ctx` matrix equals the formula
with v(r) := det φ(X−r) exactly: 0 mismatches in 10 699 entries over 33 families. Every later
end-to-end check also goes through `rmat` (§6).

*Reading of the earlier criteria in this language.*
- Proposition 4 / Criterion P (F §4) pick G as a Tutte matrix on a support H and use a triangular
  order.
- D's N_K (Proposition Q) is v = e_x + p together with G(x,·) = G_K p.
- E-PM is a balanced G on 𝒯 ∪ μ.

## 2. Theorem Q♯: every T-graph with a component of size ≥ 3

**Set-up (the x-pivot family).** Fix x ∈ X and put K = X − x.
- Take p ∈ K^K and v = e_x + p, so v_x = 1 and v_u = p_u.
- Let G_K be alternating on K, supported on 𝒯_K (the T-pairs avoiding x).
- Put q = G_K p, G(x,u) = q_u for u ∈ K, and G|_K = G_K.

Then Gv = 0:
- row u ∈ K: (G_K p)_u + q_u = 0;
- row x: q·p = pᵀG_K p = 0, since G_K is alternating in characteristic 2.

**Lemma 2 (block factorisation)** [proved by hand; = D's Proposition Q step 1–2, referee-verified].
In this family:
- every arc with x ∉ W_ij has entry 0;
- det M = Π_{i∉I_x} G(T_i)v(r_i) · det M[I_x];
- for i, j ∈ I_x, M_ij = q_{w_ij} p_{r_ij} if A_i∩B_j = {x, w_ij}, and M_ii = q_{y_i} p_{r_i} where
  T_i = {x, y_i}.

*Proof.*
1. *Arcs avoiding x.* If x ∉ W, then W ⊆ K and G_K(W) ≠ 0 would need W ∈ 𝒯, which validity
   forbids.
2. *Arcs through x.* A nonzero off-diagonal entry therefore has x ∈ A_i and x ∈ B_j.
3. *Cycles.* A vertex on a cycle of the support digraph has x ∈ A_i (an out-arc) and x ∈ B_i (an
   in-arc), so i ∈ I_x. Every permutation in the expansion of det M therefore fixes I\I_x
   pointwise.
4. *The block.* For i, j ∈ I_x, r_ij ≠ x because x ∈ A_i, so v(r_ij) = p_{r_ij}. Likewise
   r_i ≠ x. ∎

The two factors are separate polynomials in (G_K, p), so each may be shown to be nonzero at its
own specialisation. For i ∉ I_x, T_i ⊆ K, so the first factor is a product of nonzero monomials.

**Lemma 3 (which q are reachable)** [proved by hand]. Fix p with every p_u ≠ 0. As G_K ranges over
the alternating matrices supported on a graph H on K, the vector q̃ := (q_u p_u)_u ranges over
exactly the vectors whose sum is 0 on every connected component of H.

*Proof.*
1. With h_e := g_e p_u p_w for e = uw, q̃_u = Σ_{e∋u} h_e. So q̃ is the image of h under the
   vertex–edge incidence map of H, and g ↔ h is a bijection.
2. Over a field of characteristic 2, the transpose δ (f ↦ (f_u + f_w)_{uw}) has kernel exactly
   the functions constant on components.
3. Hence the image of the incidence map is the orthogonal complement of the component indicators. ∎

**Theorem Q♯** [proved by hand]. Let |X| = n+1, U = X, and the family be valid. Suppose x ∈ X
satisfies the following condition (Q♯(x)):

> every component C of 𝒯 − x with C ∩ N_𝒯(x) = {y} (a single neighbour of x) contains a point
> outside Z_x ∪ {y}.

Then det M ≢ 0 and m ≤ f. **Q♯(x) holds for every non-cut vertex x of every component of 𝒯 with at
least 3 vertices.** So the theorem applies whenever 𝒯 is not a perfect matching of X, and in
particular whenever |X| is odd.

*Proof.*
1. By Lemma 2, it is enough to find (G_K, p) in the family with det M[I_x] ≠ 0.
2. *Validity gives Z_x ∩ N_𝒯(x) = ∅.* If w ∈ N_𝒯(x), then A_i∩B_j = {x,w} would be a T-pair.
3. *Choose q̃ component by component* (all p_u ≠ 0), on the components C of 𝒯 − x:
   - if C ∩ N(x) = ∅: q̃ = 0 on C;
   - if |C ∩ N(x)| ≥ 2: q̃ supported on C ∩ N(x), all values nonzero, summing to 0. This is
     possible over an infinite field: for two points, equal values; for more, generic values
     with the last one equal to the sum of the others.
   - if C ∩ N(x) = {y}: q̃_y = q̃_u = 1 for one point u ∈ C \ (Z_x ∪ {y}), which exists by Q♯(x),
     and 0 elsewhere on C.
4. *Realise it.* By Lemma 3 (with H = 𝒯_K = 𝒯 − x) this q̃ is reached by some G_K.
5. *The block becomes diagonal.* q = q̃/p vanishes on Z_x, so every off-diagonal entry of M[I_x]
   is 0. The diagonal entry q_{y_i} p_{r_i} is nonzero, because y_i ∈ N(x) has q̃_{y_i} ≠ 0. Hence
   det M[I_x] ≠ 0.
6. *Non-cut vertices satisfy Q♯(x).* Let x be a non-cut vertex of a component Γ with |Γ| ≥ 3.
   - If deg x ≥ 2, all of N(x) lies in the single component Γ − x, so the hypothesis of Q♯(x) is
     vacuous.
   - If deg x = 1 with N(x) = {y}, then every item of I_x has T = {x,y}. So I_x has no internal
     arcs and Z_x = ∅. Also deg y ≥ 2 because |Γ| ≥ 3, and a second neighbour u of y lies in
     the component of y in 𝒯 − x.
7. *Existence of such x.* Every connected graph on ≥ 2 vertices has a non-cut vertex (a leaf of a
   spanning tree).
8. *When is there no such component?* U = X means no isolated vertices. So "every component has
   ≤ 2 vertices" means "𝒯 is a perfect matching", which forces |X| even. ∎

*Self-check of the steps.* I re-derived these points separately:
- the incidence-image statement in characteristic 2 (rank |V| − c for every graph, bipartite or
  not);
- that the specialisation may set some g_T = 0 (allowed, because only the factor det M[I_x] is
  evaluated there);
- that Gv = 0 holds identically in the family;
- that x ∉ R_{I_x}.

**Reconciliation with D's Proposition Q (task step 3).**
- *What Proposition Q proves.* D's specialisation sets λ_c = 0 on every class meeting Z_x. That
  forces q_{y} to come from a T-edge {y,u} with u ∉ Z_x, giving D's hypothesis "every
  T-neighbour of x has a T-neighbour other than x outside Z_x".
- *How Q♯ completes it.* Lemma 3 shows that only the **values of q at points** matter, not which
  edges are nonzero. So connectivity through Z_x is enough. This is exactly what completes
  Proposition Q.
- *When Proposition Q fails.* Only when every leaf of 𝒯 sits in a K₂ component and every other
  vertex is blocked. Q♯ fails only for perfect matchings. D's single failure (1 / 43 180) is a PM
  family.
- *Unified view.* For v of full support, the x-pivot family is the cycle-space family of
  H = 𝒯 ∪ star(x) (§3, with h_{xu} = Σ of h over the T-edges at u). Lemma 2 is then the
  strong-component factorisation: star(x)-labelled arcs have all their cycles inside I_x.

**Criterion P / Conjecture P (task step 1).**
- *Precise statement.* Conjecture P (F §4.2): for |X| = n+1 odd and U = X, there is a linear order
  on I such that for every r ∈ R, X − r has a perfect matching using only T-pairs and labels of
  forward arcs. By F's Criterion P (Proposition 4 with a generic Tutte matrix), it implies m ≤ f.
- *Status.* Theorem Q♯ **makes Conjecture P unnecessary** for the bound and for Lemma N. Q♯'s
  certificate is block-triangular with a non-generic G (its special point has g_T = 0 on some
  T-edges), so it is not a Criterion-P certificate. Conjecture P itself stays an open but now
  irrelevant combinatorial statement; F's computation certifies all 7 751 odd cores.
- *The rigid structure used.* Y_i = X − r_i. It gives |A_i∩B_j| ≥ 1 automatically, every
  off-diagonal intersection a pair or larger, and v(r_ij) as the only "projection" data.

**Computed** (`qsharp.py`, `logs/qsharp_final.*`; generic draws re-tried on a random zero).
- (a) *Generic G_K.* Arcs avoiding x are 0, the support condition holds, the diagonal outside I_x is
  nonzero, det M ≠ 0 and det M[I_x] ≠ 0.
- (b) *The special G_K of the proof.* M[I_x] is diagonal with nonzero diagonal.

| set | non-PM families | OK | odd / even |
|---|---|---|---|
| D's np1 (all) | 43 179 | 43 179 | 29 862 / 13 317 |
| F's U = X, excess-1 cores | 10 829 | 10 829 | 7 751 / 3 078 |
| adversarial near-PM (§6) | 19 315 | 19 315 | 12 480 / 6 835 |

- Three generic draws hit a zero determinant. Their special points (the proof) passed, and they
  passed 20/20 on fresh draws.
- End to end, with the referee's field and `rmat.Ctx` (`e2e.py qsharp`): **240/240** (120 np1,
  120 cores). Every nonzero off-diagonal entry is an arc with x ∈ A_i∩B_j, and det M ≠ 0.

## 3. Theorem C: the cycle criterion

**Theorem C** [proved by hand]. Let |X| = n+1, U = X, and the family be valid. Let E be a set of
non-T pairs such that:

- (i) every T-edge lies on a cycle of H = 𝒯 ∪ E;
- (ii) the arcs whose label lies in E form an acyclic digraph.

Then det M ≢ 0, so m ≤ f. (Pairs that label no arc may always be put in E.)

*Proof.*
1. *A cycle-space vector.* Let h = Σ_γ c_γ 1_γ be a generic K-combination of a cycle basis of H.
   Every vertex sum Σ_{e∋u} h_e is 0 (each cycle contributes 0 or 2). By (i), h_e ≠ 0 on every
   T-edge.
2. *The pair (G, v).* Take v with all v_u ≠ 0, g_e = h_e/(v_u v_w), and G = Σ g_e e_u∧e_w. Then
   (Gv)_u = v_u⁻¹ Σ_{e∋u} h_e = 0.
3. *Triangularity.* Off-diagonal entries G(W)v(r) are nonzero only for labels in H\𝒯 = E (labels
   are never T-pairs). Ordering topologically by (ii) makes M triangular.
4. *Diagonal.* M_ii = g_{T_i} v(r_i) ≠ 0. Apply Lemma 1. ∎

*Remarks.*
- **Converse.** For v of full support, (G, v) with Gv = 0 ⇔ h in the cycle space of supp G. So (i)
  is necessary for a triangular certificate with full-support kernel vector.
- E-PM is E = μ (𝒯 ∪ μ is a union of alternating cycles, and "balanced" is h).
- **Dual form.** For a fixed order, (i) holds for E = all forward-only pairs iff every "odd cut"
  (one T-pair split, the others on one side) is crossed by a forward-only pair.
- **Strong-component refinement** [proved by hand]. For any polynomial family of (G,v),
  det M = Π det M[C] over the strong components C of the generic support digraph, and each factor
  may be specialised separately.
  - Consequence: in the family 𝒯 ∪ star(z) ∪ star(z'), with P = {z,z'} ∈ 𝒯, every component
    containing no item with T_i = P is certified by star(z) alone.
  - (`pmsc.py`) This "pair pivot" still fails on D's N1 counterexamples #1 and #3, whose hard
    component has 22–80 items for every P. So global structures (matchings) are needed there.

## 4. Perfect-matching T-graphs (the only case left)

Here X = P_1 ⊔ … ⊔ P_t, |X| = 2t = n+1 and 𝒯 = {P_k}. Z_x = ∅ for every x (x is a leaf).

**Theorem Q♯⁺ (free pair)** [proved by hand].
- *General statement.* Theorem Q♯ remains true with 𝒯_K replaced by H_K = 𝒯_K ∪ Free_K, where
  Free_K is the set of pairs inside K that label no arc. Lemma 2's step 1 still holds, since a
  label is neither a T-pair nor free. Lemma 3 is applied to H_K. The condition becomes: every
  component C of H_K with C ∩ N(x) = {y} has a point outside Z_x ∪ {y}.
- *For PM.* It holds at x iff the partner x' of x has a pair {x', s}, s ≠ x, labelling no arc.
- **So a PM family with at least one non-T pair labelling no arc satisfies m ≤ f.** Take the free
  pair {u,w}, put x' = u and x = the partner of u.

**Saturated PM families** (every non-T pair labels an arc) [open]. In this case Theorem C needs E
to be an edge cover, and in every family found E is a perfect matching disjoint from 𝒯, i.e.
E-PM.

| PM set | families | free pair (Q♯⁺, proved) | saturated | saturated with good disjoint μ (Theorem C) |
|---|---|---|---|---|
| D's pm + N1 cex + E's exception | 21 033 | 17 649 | 3 384 | 3 384 |
| F's PM cores (5,6), (5,8), (6,7) | 3 653 | 456 | 3 197 | 3 197 |
| adversarial PM (§6) | 13 304 | 8 670 | 4 634 | 4 634 |

- The F-core row is the same families as D's a ≥ 5 part, after reduction.
- **All** PM families are certified by Theorem C (`cyccrit.py`, CP-SAT with per-T-pair unit flows
  and order variables). Every solution is rebuilt numerically: h comes from a random cycle-basis
  combination, M is checked triangular with nonzero diagonal, and det M ≠ 0. There are 0
  failures.
- End to end through `rmat` (`e2e.py cyc`): **125/125** (120 pm, 4 N1 cex, E's exception).
- Labelled edges needed: 0 for 8 698 families; 1–5 for the rest with a free pair; t (a perfect
  matching) for every saturated family.
- *Sizes of saturated families.* At (5,6) m = 25–44 (f = 75); at (5,8) 49–85 (f = 154); at (6,7)
  61–121 (f = 276).
- For a = 4, the bound for saturated families also follows from Theorem 4.

## 5. Theorem P6 (T-pair in split position) — verification and measurement

**Verified** [re-derived by hand]. Let P = {p,q} ∈ 𝒯, and suppose every item has T_i = P, or
p ∈ S_i, q ∈ C_i, or q ∈ S_i, p ∈ C_i.

- *The T_i = P class.* For i ≠ j in it, A_i∩B_j = P ∪ (S_i∩C_j). This is not equal to P, so
  S_i∩C_j ≠ ∅, while S_i∩C_i = ∅. So it is a Bollobás system of type (a−2, b−2), giving at most
  C(n−2, a−2) items.
- *The class p ∈ S_i, q ∈ C_i.* For i, j in it, p ∉ B_j and q ∉ A_i. So
  (A_i−p)∩(B_j−q) = A_i∩B_j, and T_i is untouched (sizes a−1, b−1). The down-set only shrinks, so
  the class is valid of type (a−1, b−1).
- *The third class* is symmetric.

Hence m ≤ C(n−2,a−2) + 2·m_max(a−1,b−1), and with (I1) this is exact for f. It is a bound-level
reduction, conditional on the (a−1, b−1) case, like F's induction.

**Measured** (`p6count.py`, `logs/p6count.out`): families with a split T-pair.

| set | non-PM | PM |
|---|---|---|
| F's U = X cores | 3 / 10 829 | 0 / 3 653 |
| D's np1 | 328 / 43 179 | 0 / 1 |
| D's pm | — | 5 555 / 21 028 |

In cores, an item with r_i ∈ P, or with |T_i ∩ P| = 1, blocks the split. So P6 does not shrink the
U = X core list. In any case the non-PM cores are proved by Q♯, and P6 only helps on some
uncored PM families.

## 6. Adversarial families (`gen_adv.py`, `data/adv_*.jsonl`)

T-pairs were drawn only from a prescribed pool as close to a perfect matching as possible:
- a perfect matching;
- PM + one edge;
- PM on N−4 points + P₄;
- a matching on N−3 points + P₃ or a triangle (odd N).

Each was grown by random greedy with the referee's `can_add`, at (3,4), (4,5), (5,5), (5,6),
(5,7), (5,8), (6,6), (6,7), (7,7), and validity was re-checked.

| set | families | result |
|---|---|---|
| odd N (P₃ / triangle), up to (7,7) | 12 480 | Q♯: 12 480 / 12 480 |
| even N, non-PM | 6 835 | Q♯: 6 835 / 6 835 |
| even N, PM, (3,4) to (6,7) | 13 304 | free pair (Q♯⁺): 8 670; saturated: 4 634, every one certified by Theorem C with a disjoint μ |

## 7. Sharpest open statement

**Conjecture S (saturated perfect matchings)** [open, purely combinatorial]. Let |X| = n+1 = 2t,
𝒯 a perfect matching of X, the family valid, and every non-T pair the label of some arc. Then
some perfect matching μ of X disjoint from 𝒯 has acyclic μ-labelled arcs (or, more weakly,
Theorem C's set E exists).

- With Theorems Q♯, Q♯⁺ and C, this would give the full **|X| = n+1, U = X** case.
- With Corollary O1, it would give the conjecture for every ground set of size n+1.
- E's exception to the disjoint form (`pm_no_disjoint_mu`) is *not* saturated, and it is proved by
  Q♯⁺.

## 8. Notes on the referee rounds

I use only these refereed results:
- (G3) with Lemma R (the rank bound);
- Lemma 1's ingredients (CALBET.md (G4));
- D's Proposition Q steps (verified in round 2).

I do not use E's Theorem A, the Proposition E kernel form, or any unrefereed reduction. Theorems
Q♯, Q♯⁺ and C are new and unrefereed. The constructions are explicit (G, v) pairs, so the
round-2 caveat on full-rank factors φ̄ does not arise: φ is built directly from v (Lemma 1, step
5).

## Files (`compute/calbet/g/`)

- `gcommon.py`: loaders (np1, pm, F's cores, N1 cex, E's exception, jsonl), structure, the
  formula M_ij = G(W)v(r).
- `check_formula.py`: Lemma 1 against `rmat`.
- `qsharp.py`: Theorem Q♯ (generic and proof specialisations).
- `cyccrit.py`: Theorem C search with numerical rebuild.
- `pmpivot.py`, `pmsc.py`: pair pivot, and strong-component pair pivot (negative results).
- `pmstats.py`: PM split into free / saturated.
- `p6count.py`: Theorem P6 measurement.
- `gen_adv.py`: adversarial generator.
- `e2e.py`: end-to-end checks in the referee's field.
- Logs: `logs/` (JSON lines, relative names only). Data: `data/adv_*.jsonl`.
