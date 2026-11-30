# Calbet two-families conjecture: the saturated perfect-matching case (agent I)

Notation as in CALBET.md and CALBET_C–G.md. n = a+b−2, T_i = A_i∩B_i, S_i = A_i∖T_i,
C_i = B_i∖T_i, Y_i = A_i∪B_i = X − r_i. 𝒯 is the T-graph. Validity: A_i∩B_j ∉ ↓𝒯 for i ≠ j.

Throughout, |X| = n+1 and U = X. In the perfect-matching (PM) case, |X| = 2t and 𝒯 is a perfect
matching of X. An **arc** (i,j) has |A_i∩B_j| = 2; its label is W_ij and r_ij is the point outside
A_i∪B_j. K is an infinite field of characteristic 2. Code and logs are in `compute/calbet/i/`.

## Outcome: **PROVED a subclass**; Conjecture S itself stays **OPEN**

**Main result.** There is a new det-level certificate, Theorem D′ (§3), and it certifies **every
PM family tested**. It does not need a matching μ, and it does not need saturation.

1. **Lemma V (v-elimination)** [proved by hand; computed check 580/580] (§1).
   - For |X| = n+1 and U = X: det M(G,v) = Π_i v(r_i)/v(T_i) · det H(h).
   - Here h_uw = G_uw v_u v_w ranges over the cycle space 𝒵 of K_X (every vertex sum is 0).
   - H_ii = h(T_i), H_ij = h(W_ij) on arcs, and 0 otherwise.
   - So Lemma N for the family is a statement about the single polynomial det H on 𝒵.
2. **Theorem D′ (pair-star degeneration)** [proved by hand] (§3). Fix a T-pair P = {x,x'}.
   - The *hard* items are of three kinds:
     - Π: T_i = P;
     - α: x ∈ S, x' ∈ C;
     - β: x ∈ C, x' ∈ S.
   - The matrix M_0(x) lives on the hard items. Its entries are free parameters a'_w (w ∈ X∖P) and
     β_Q (Q ∈ 𝒯 − P).
   - **If det M_0(x) ≢ 0, then m ≤ f.**
   - The proof is an explicit one-parameter family h_ε ∈ 𝒵. The lowest ε-coefficient of det H is
     Π β · det M_0.
3. **Subclasses with purely combinatorial hypotheses** [proved by hand] (§4). Each is a special case
   of Theorem D′ or of G's Theorem C.
   - **(D-wf) weakly free pair.** Some pair {x,w0} labels no arc going from an item with x' ∈ B to an
     item with x' ∈ A. This strictly contains G's Q♯⁺ (a free pair) for PM families.
   - **(D0)** an explicit digraph D_0(x,w0) is acyclic.
   - **(SS) swapped star.** E = star(x) − {x,s} + {x',s} has acyclic labelled arcs (a Theorem C
     instance).
   - Coverage of the 8 018 saturated families: (D-wf) 5 484, (D0) 7 829, (SS) 7 825, (D0 or SS)
     7 830.
4. **Computed coverage of Theorem D′.** det M_0(x) ≢ 0 holds as follows:
   - **for every** x, in all 8 018 saturated families and in all 18 897 new adversarial saturated
     families (including the new parameter pairs (6,9) and (7,8), N = 14, m ≤ 259);
   - **for some** x, in all 26 319 non-saturated PM families. In 7 of these (a = 4), one x fails.
   - So all 53 234 PM families tested are det-certified.
   - End to end through the referee's `rmat` and `rgf`: 60/60 random families, 17/17 hard ones, and
     10/10 new (6,9)/(7,8) families.
5. **Conjecture S** (a good disjoint μ) [computed, not proved].
   - It holds in all 8 018 stored families and in all 18 897 new ones.
   - But the fraction of good μ falls to **0.2%** at (6,7). So no averaging argument is available,
     and Theorem D′ is the better route.
6. **Idea (1) of the brief fails** (§5). Saturation does not force m to be small: m reaches 121 at
   (6,7) and 259 at (7,8). The count m(m−1) ≥ 2t(t−1) is trivially met.

7. **The coordinator's block route** (§7).
   - M_0 does not factorise over the P6 classes. Its diagonal blocks are scalar diagonal
     (σI, diag β_T), and every case tested has cross entries (646/646).
   - A det-level P6 is proved (Proposition P6-det): if the P6 hypothesis o_P = ∅ holds, Lemma N
     reduces to the two (a−1, b−1) split families, and the Bollobás class costs nothing.
   - But only 1 of the 8 018 saturated families has such a P.

**Sharpest open statement.** *Conjecture D′*: for every PM family with |X| = n+1 and U = X, some
orientation x has det M_0(x) ≢ 0. With Theorem D′ and G's Theorem Q♯, this would close
|X| = n+1, U = X.

- In the data it even holds for every x in every saturated family. That is a stronger statement,
  and it is false for 7 small non-saturated a = 4 families.
- Conjecture D′ involves only the items in the split position of a single T-pair (Theorem P6's
  classes). This is much more local than Conjecture S.

---

## 1. Lemma V: eliminating v

**Lemma V** [proved by hand]. Let |X| = n+1, U = X, and the family be valid. Let v have full
support, let G be alternating with Gv = 0, and put h_uw := G_uw v_u v_w. Then:

- h ∈ 𝒵 := {h ∈ K^{(X choose 2)} : Σ_w h_uw = 0 for every u};
- every h ∈ 𝒵 arises this way, from any full-support v;
- det M(G,v) = Π_i [v(r_i)/v(T_i)] · det H(h).

Here M is G's Lemma 1 matrix (M_ij = G(W_ij)v(r_ij), M_ii = G(T_i)v(r_i)). The matrix H has
H_ii = h(T_i), H_ij = h(W_ij) on arcs, and 0 when |A_i∩B_j| ≥ 3. We write v(S) = Π_{s∈S} v_s.

*Proof.*
1. *h ∈ 𝒵.* (Gv)_u = Σ_w G_uw v_w = v_u⁻¹ Σ_w h_uw. Conversely, G_uw := h_uw/(v_u v_w) is
   alternating and has Gv = 0.
2. *Arc identity.* For an arc (i,j) with label W = W_ij:
   - X − B_j = A_i − W + r_ij, because |A_i∩B_j| = 2 and A_i∪B_j = X − r_ij;
   - A_j = (X − r_j − B_j) ∪ T_j, because A_j∪B_j = X − r_j and A_j∩B_j = T_j.
   - So, as indicator vectors, 1_{A_j} = 1_{A_i} − 1_W + 1_{r_ij} − 1_{r_j} + 1_{T_j}.
   - Each operation is legal: W ⊆ A_i; r_ij ∉ A_i; r_j ∈ A_i − W + r_ij because r_j ∉ B_j; and
     T_j ⊆ B_j is disjoint from X − B_j.
   - For i = j the same identity holds trivially (W = T_i, r_ii = r_i).
3. *One term of the determinant.* The term of a permutation σ is
   Π_i h(W_{iσ(i)}) · Π_i v(r_{iσ(i)})/v(W_{iσ(i)}).
4. *The v-monomial is the same for every σ.* By step 2,
   1_{r_iσ(i)} − 1_{W_iσ(i)} = (1_{A_σ(i)} − 1_{A_i}) + (1_{r_σ(i)} − 1_{T_σ(i)}).
   Summed over i, the first bracket telescopes to 0. The second sums to Σ_j (1_{r_j} − 1_{T_j}).
   So every term carries the monomial Π_j v(r_j)/v(T_j).
5. Signs do not matter in characteristic 2. ∎

*Check* (`lemmaV.py`): both sides were compared for random (G,v) with Gv = 0, on 300 saturated
families and 280 odd np1 families. Result: **580/580 equal**.

*Consequences.*
- Lemma N for an |X| = n+1, U = X family ⇔ **det H ≢ 0 on 𝒵**.
- For PM families, h ∈ 𝒵 forces h(P) = Σ_{w ∉ P} h(p w) at each endpoint p of each T-pair P. So h
  can never be supported on 𝒯 alone. This is the PM obstruction in its cleanest form.

**Remark W (free choice of witnesses)** [proved by hand; the family-witness case is computed,
`testsets.py`, 15/15].
- The rank bound only needs the rows e_{A_i} to be independent in the meet pairing. The columns may
  be *any* test (a−1)-sets L_j, with entries H′(i,L) = Σ_{Q ⊆ A_i, |Q|=2, A_i∖Q ⊆ L} h(Q).
- The family's own choice is L_j = X − B_j.
- So m ≤ f follows from any h ∈ 𝒵 and any L_1, …, L_m with det H′ ≠ 0, and this involves the A_i
  alone. The proof: the pairing factors through G∧W_v ≅ Λ^{a−2}(K^n), and Lemma R bounds its rank.
- This is not used below. It is recorded as extra freedom for future certificates.

## 2. Ideas tried that do not work as proofs (computed)

| idea | result |
|---|---|
| (1) counting arcs against pairs | saturation is reached by large families: m up to 121 at (6,7), 259 at (7,8); f is not approached |
| random-μ averaging | the fraction of good disjoint μ falls to 0.002 at (6,7) (`allgood.py`, all 8 018) |
| linear point potential Ψ(i) = π(A_i) certifying a good μ | only 359/2 682 good μ; with T- and r-terms 2 056/2 132 (`linpot*.py`) |
| "edge digraph" on μ (f → e if an item has in-label f and out-label e) | acyclic for some μ in only 49/86 families; the crude version in 0 (`edgedig.py`) |
| canonical item orders + forward-only pairs (G's dual form of Theorem C) | rarely works (`orders.py`) |
| H's MD_2 reduction (SAT) | finds a split on a small family; > 170 s on the next one; not pursued (`mdtest.py`) |
| x-pivot with modified witnesses for I_P (Remark W) | det ≠ 0 only sometimes (`testsets.py`, `ts_struct.py`) |

Two structural facts come out of this:
- Arcs inside one T-class do not exist, because T_i = T_j = P forces |A_i∩B_j| ≥ 3.
- Each label's arcs go from {i : W ⊆ A_i} to {j : W ⊆ B_j}, which are disjoint sets. So no label
  closes a cycle on its own.

## 3. Theorem D′: the pair-star degeneration

**Set-up.**
- Fix a T-pair P = {x,x'} and put K = X − P (2t−2 points, perfect matching 𝒯_K = 𝒯 − P). Q(u)
  denotes the T-pair containing u, and ū the partner of u.
- Parameters: ε, a'_w (w ∈ K) and β_Q (Q ∈ 𝒯_K). Put σ := Σ_{w∈K} a'_w.
- Define h_ε on pairs (all other pairs get 0):
  - h(x,w) = ε a'_w;
  - h(x',w) = β_{Q(w)} + ε a'_{w̄};
  - h(Q) = β_Q + ε(a'_w + a'_{w̄}) for Q = {w,w̄} ⊆ K;
  - h(P) = εσ.

**h_ε ∈ 𝒵** [checked by hand; asserted in code].
- At w ∈ K: (β+ε(a'_w+a'_w̄)) + εa'_w + (β+εa'_w̄) = 0.
- At x: εσ + Σ_w εa'_w = 0.
- At x': εσ + Σ_w β_{Q(w)} + εΣ_w a'_{w̄} = εσ + 0 + εσ = 0, since each β_Q appears twice.

**Classes.** For an item i, record the states of x and x' (T, S, C or R):
- **Π**: T_i = P;
- **α**: x ∈ S_i, x' ∈ C_i;
- **β**: x ∈ C_i, x' ∈ S_i;
- **o**: everything else.

**Lemma D1 (support)** [proved by hand]. In H(h_ε), the nonzero off-diagonal entries are the arcs
whose label meets P. Every item lying on a directed cycle of these arcs is in Π ∪ α ∪ β. Among those
items, the arcs are:

- x-labelled ({x,u}): Π→β, α→Π, α→β;
- x'-labelled ({x',u}): Π→α, β→Π, β→α;
- none inside a single class.

*Proof.*
1. *Labels.* A label is never a T-pair, by validity. So a nonzero label contains x or x'.
2. *Arcs labelled {x,·}* go from x ∈ A_i to x ∈ B_j. Arcs labelled {x',·} go from x' ∈ A to
   x' ∈ B.
3. *Items on a cycle.* Such an item has an in-label and an out-label. Check the four cases of
   (in, out) ∈ {x, x'}²:
   - (x, x): x ∈ A∩B = T, so T = P.
   - (x', x'): likewise T = P.
   - (x, x'): x ∈ B and x' ∈ A. If x ∈ T then T = P. Otherwise x ∈ C and x' ∈ S, which is class β.
   - (x', x): x' ∈ B and x ∈ A. This gives Π or α.
4. *The directions* follow from the states.
5. *No Π→Π arc:* A_i∩B_j = P ∪ (S_i∩C_j) has at least 3 points by validity.
6. *No α→α arc:* it would need x ∈ B_j or x' ∈ A_i. β→β is symmetric. ∎

**Lemma D2 (order count)** [proved by hand]. Consider the term of a permutation σ in det H(h_ε). Its
ε-order is at least |Π|, with equality iff σ uses no β→α arc.

*Proof.*
1. *Orders of the entries.* Off-diagonal x-labelled entries have order 1. Π-diagonal entries (h(P))
   have order 1. Everything else has order 0.
2. *Cycles.* By Lemma D1, the non-trivial cycles of σ lie in Π ∪ α ∪ β.
3. *Count on one cycle C of σ.*
   - Every arc out of α is x-labelled, and every arc into α is x'-labelled.
   - So #x-arcs(C) = |α∩C| + #(Π→β).
   - Also |Π∩C| = #(Π→β) + #(Π→α), and |α∩C| = #(Π→α) + #(β→α).
   - Hence #x-arcs(C) − |Π∩C| = #(β→α arcs of C) ≥ 0.
4. Fixed points of σ in Π contribute 1 each. ∎

**Definition (M_0).** M_0(x) is the matrix of leading coefficients on Π∪α∪β, with every β→α entry
set to 0:

- *Diagonal:* σ on Π; β_{T_i} on α and β.
- *x-arcs* labelled {x,u} (Π→β, α→Π, α→β): a'_u.
- *x'-arcs* labelled {x',u} (Π→α, β→Π): β_{Q(u)}.
- *Everything else:* 0.

**Theorem D′** [proved by hand]. If det M_0(x) ≢ 0 as a polynomial in (a', β), then Lemma N holds
for the family, so m ≤ f.

*Proof.*
1. *The lowest coefficient.* By Lemma D2, the coefficient of ε^{|Π|} in det H(h_ε) is the sum over
   permutations without β→α arcs of products of leading coefficients.
2. *It factors.* Items in o lie on no support cycle, so they are fixed, each with leading
   coefficient β_{T_i}. So the coefficient equals Π_{i∈o} β_{T_i} · det M_0(x). Every lower
   coefficient vanishes.
3. *Specialise.* So det H(h_ε) ≢ 0 in K[ε, a', β], and since K is infinite some specialisation
   gives det H ≠ 0.
4. *Back to (G,v).* Take any full-support v. Lemma V gives det M(G,v) ≠ 0, and G's Lemma 1 with the
   refereed rank bound (G3) and Lemma R gives m ≤ f. ∎

*Self-check of the steps.*
- Validity was used for: labels are non-T; no Π→Π arc; Lemma 1.
- The ε-term of h(x',w) and of h(Q) never enters M_0. It is needed only for h ∈ 𝒵.
- Π-diagonal entries are εσ with leading coefficient σ ≠ 0. α/β diagonals have leading coefficient
  β_T ≠ 0.
- The count in Lemma D2 used only the class directions of Lemma D1.
- A β→α entry has order 0 but raises the order of any cycle through it. That is why it is dropped:
  this is the tropical gain over Theorem C, which would need the β→α arcs to be acyclic too.

**Theorem D (single point)** [proved by hand]. Specialise a' = e_{w0} for some w0 ∈ K. Then σ = 1,
and the only x-arcs left are those labelled {x,w0}. Call this M_0(x,w0); its digraph D_0(x,w0) has:

- b-arcs Π→α and β→Π (any label {x',·});
- a-arcs α→β, α→Π and Π→β labelled {x,w0}.

If D_0(x,w0) is acyclic, M_0(x,w0) is triangular with nonzero diagonal (1 and β_T). Hence
det M_0(x) ≢ 0, and m ≤ f.

## 4. Combinatorial subclasses [proved by hand]

**(D-wf) Weakly free pair.** Suppose some x and w0 ∈ X∖{x,x'} are such that no arc labelled {x,w0}
goes from an item with x' ∈ B to an item with x' ∈ A. Then m ≤ f.

*Proof.*
1. *There are no a-arcs in D_0(x,w0).* Their tails lie in Π∪α, where x' ∈ B. Their heads lie in
   Π∪β, where x' ∈ A.
2. *The b-arcs alone are acyclic.* Without a-arcs, α items have no out-arcs and β items have no
   in-arcs. Π→Π arcs do not exist. So no cycle exists.
3. Apply Theorem D. ∎

- **This contains Q♯⁺ for PM families.** If {x,w0} labels no arc at all, the hypothesis is vacuous.
  G's Q♯⁺ is exactly "some pair labels no arc" (with G's x' playing our x).
- So (D-wf) replaces "free pair" by "a pair whose arcs avoid one orientation pattern".

**(D0)** D_0(x,w0) is acyclic for some (x,w0) (Theorem D).

**(SS) Swapped star.** E = {x u : u ∈ K, u ≠ s} ∪ {x' s} has acyclic E-labelled arcs. This is
Theorem C:
- every T-pair Q ⊆ K, Q ≠ Q(s), lies on a triangle x-u-ū;
- Q(s) and P lie on the 4-cycle x-s̄-s-x'.

**Coverage of the 8 018 saturated families** (`census_d.py`, `swapstar_all.py`).

| criterion | (4,5) | (4,7) | (5,6) | (5,8) | (6,7) | total |
|---|---|---|---|---|---|---|
| families | 223 | 54 | 4 182 | 2 028 | 1 531 | 8 018 |
| (D-wf) weakly free pair | 211 | 54 | 3 289 | 1 344 | 586 | 5 484 |
| (D0) acyclic | 218 | 54 | 4 108 | 2 027 | 1 422 | 7 829 |
| (SS) swapped star | — | — | — | — | — | 7 825 |
| Theorem D, det M_0(x,w0) ≠ 0 | 223 | 54 | 4 179 | 2 028 | 1 520 | 8 004 |
| Theorem D′, det M_0(x) ≢ 0 for some x | 223 | 54 | 4 182 | 2 028 | 1 531 | **8 018** |

- The 14 families missed by single-point Theorem D were rechecked with 6 fresh draws for every
  (x,w0): all are genuine misses. Full Theorem D′ certifies each of them for every x
  (`m0retry.py`).
- Swapped-star failures are almost all blocked by 2-cycles Π ↔ α or Π ↔ β (`swapfail.py`). The
  tropical drop of β→α arcs is what lets D′ get past them.

## 5. Computed evidence for Theorem D′ and Conjecture D′

| set | families | det M_0(x) ≢ 0 for every x | for some x |
|---|---|---|---|
| saturated, stored (`census_full_sat`) | 8 018 | 8 018 | 8 018 |
| saturated, NEW adversarial (5,6), (5,8), (6,7), (6,9), (7,8) (`census_full_new`) | 18 897 | 18 897 | 18 897 |
| non-saturated PM (`census_full_free`) | 26 319 | 26 312 | 26 319 |

- *Method.* Generic parameters over GF(2^16), up to 3 draws per x. A failure was re-drawn 10 times
  (`badx.py`).
- *The 7 non-saturated exceptions* (a = 4, m = 10–12, one bad x each) are genuine: det M_0(x) ≡ 0
  there.
- *But the generic det on the whole pair-star space is nonzero* for those x, at higher ε-order. It
  is nonzero for every P in all 8 018 saturated families (`fp_generic.py`).
- *End to end* through the referee's field and meet matrix (`e2e_full.py`, `e2e_new.py`). The exact
  h_ε is built, G = h/(vv), φ is built from v as in G's e2e, and det is taken with `rgf`:
  - 60/60 random saturated families;
  - 17/17 hard ones (the 14 single-point misses and the 3 saturated N1 counterexamples);
  - 10/10 new (6,9)/(7,8) families with m up to 259.
- *New adversarial families.* G's `gen_adv.py pm` was run at (5,6), (5,8), (6,7), (6,9), (7,8)
  (150 s each), giving 23 267 PM families, 18 897 of them saturated.
  - **Conjecture S holds in all 18 897** (`conjS_new.py`: a search with pruning on partial cycles).

**Conjecture D′** [open]. For every |X| = n+1, U = X family whose T-graph is a perfect matching,
some orientation (x,x') of some T-pair has det M_0(x) ≢ 0.

- With Theorem D′ and G's Q♯, this proves Lemma N, and hence the bound, for every |X| = n+1 family.
- In the data, every orientation works in every saturated family (26 915 / 26 915).
- M_0 involves only the hard items of P. These are P6's three classes, which reduce to the
  (a−2,b−2) Bollobás system (S_i, C_i) on K and to two valid (a−1,b−1) families on K. All arcs of
  M_0 are single-point intersections of the reduced sets, for example S_i ∩ (B_j − x') = {u}.
- A proof by induction through this reduction looks like the natural next step. It was not found
  here.

## 6. Answer to the coordinator (H's survivors)

- Theorem D′ does **not** extend directly to H's case (|U| = n, 𝒯 a PM of U, X∖U = {x,y}).
- Both Lemma V and Theorem D′ rest on G's Lemma 1 formula M_ij = G(W)v(r). That formula needs
  |X| = n+1 and U = X: every cross intersection has size ≥ 2, and A_i∪B_j misses at most one point.
- With |X| = n+2, a generic projection has a 2-dimensional kernel. The meet entries are then sums
  over pairs Q ⊇ A_i∩B_j with 2×2 minors of the kernel, not single h-values.
- The pair-star *idea* (put all the weight of h on pairs meeting one T-pair P, scale the x-side by
  ε, and drop the order-raising arcs) is generic. A version for excess 2 would need a new Lemma V for
  that formula.
- I did not run anything on `h/data/survivors.jsonl`.

## 7. Coordinator's block route for Conjecture D′ (P6 classes): it does not work as stated

**Question.** Does det M_0(x) factorise, or become block triangular, across the three P6 classes?
- Π: T = P, a Bollobás (a−2, b−2) system;
- α and β: the split classes, giving valid (a−1, b−1) families on K = X − P.

If so, induction on a+b would close Conjecture D′.

### 7.1 (a) The cross blocks do not vanish; they are all of M_0 [proved by hand + computed]

- **The diagonal blocks of M_0 are diagonal matrices.**
  - M_0[Π,Π] = σ·I, because Π→Π arcs do not exist (|A_i∩B_j| ≥ 3).
  - M_0[α,α] = diag(β_T) and M_0[β,β] = diag(β_T). An α→α arc has its label inside K, and h_ε = 0
    on pairs inside K. The β case is the same.
  - If the cross blocks vanished, det M_0 = σ^{|Π|} Π β_T ≠ 0 trivially. This is exactly the
    (D-wf)/(D0) situation of §4.
- **Computed** (`blocks.py`, 60 saturated families × every x, 646 cases):

| check | result |
|---|---|
| off-diagonal entries inside the Π, α or β blocks | 0 |
| M_0 block triangular for some order of (Π, α, β) | **0 / 646** |
| both Π→α and α→Π cross entries present | 646 / 646 |
| det M_0 = product of the diagonal-block determinants | 2 / 646 |

So the content of Conjecture D′ is entirely in the cross blocks Π→α, α→Π, Π→β, β→Π and α→β.

### 7.2 (b) What the blocks are

- **The Π block is σ·I.** It is not a Bollobás meet matrix: the Bollobás structure of (S_i, C_i)
  is invisible at this order.
- **The split blocks are diag(β_T).** They are not the meet matrices of the reduced families.
- **The reduced families themselves** (`blocks.py`, 646 checks over the 60 families):
  - α′ = {(A − x, B − x')} and β′ = {(A − x', B − x)} are valid (646/646);
  - they live on K (|K| = n′+1) in 640/646 cases;
  - they have U = K with a perfect-matching T-graph in 416/646;
  - their generic Lemma-N determinant is nonzero in 416/416.

  So when U = K, the induction would stay inside the |X| = n+1 class.
- **Why their meet matrices do not appear.** Every one of their 24 872 internal arcs is labelled
  by a pair inside K. The pair-star space gives those pairs h = 0.

### 7.3 Turning h on inside K: a det-level P6, but only when P6's hypothesis holds

Put h = h_K + ε g, where:
- h_K is a generic cycle-space vector of the complete graph on K;
- g(x,w) = g(x',w) = a_w, and g(P) = Σ_w a_w. These are the triangles x-w-x', and g ∈ 𝒵.

Let o_P be the set of items in none of Π, α, β.

**Proposition P6-det** [proved by hand]. Suppose o_P = ∅ (Theorem P6's hypothesis). Then the
lowest ε-coefficient of det H is (Σa)^{|Π|} · det H_{α′}(h_K) · det H_{β′}(h_K).

*Proof.*
1. *No pair inside K labels an arc touching Π, or between α and β.*
   - Π_i → j with label inside K needs x, x' ∉ B_j, so j ∈ o.
   - j → Π_i with label inside K needs x, x' ∉ A_j, so j ∈ o.
   - α→β labels contain x, and β→α labels contain x'.
2. *So with o = ∅, labels inside K occur only on α→α and β→β arcs.* These are exactly the arcs
   of α′ and β′, with the same labels: A_j∩B_{j'} = A′_j∩B′_{j'}.
3. *Orders.*
   - Pair arcs labelled inside K have order 0.
   - Arcs whose label meets P have order 1.
   - The Π diagonal Σa has order 1.
   - The α/β diagonals h_K(T) have order 0.
4. *Moving a Π item costs.* By step 1, a moved Π item has a P-labelled out-arc and a P-labelled
   in-arc. The in-arc's tail is not in Π (no Π→Π arcs), so it is an extra P-labelled arc. Counting
   P-labelled arcs per cycle, a permutation that moves a Π item has order ≥ |Π| + 1.
5. *Mixing α and β costs.* A cycle mixing α and β uses P-labelled arcs and also has order > |Π|.
6. *Conclusion.* The lowest terms fix Π and permute α and β inside themselves. ∎

**Corollary.**
- Lemma V and G's Lemma 1 hold for α′ and β′: their cross intersections inherit |·| ≥ 2, and
  |A′∪B′| = |K| − 1.
- So, when o_P = ∅, Lemma N for the family follows from Lemma N for the two (a−1, b−1) split
  families. **The Bollobás class costs nothing at det level.** This is the det-level form of P6
  that the coordinator asked for.

**Scope** (`p6det.py`).

| set | families | families with a P with o_P = ∅ |
|---|---|---|
| saturated | 8 018 | **1** |
| non-saturated PM | 26 319 | 9 540 |

- At a random point of h_K + εg, det H ≠ 0 in all 9 541 cases.
- Split families on n′+1 points: generic Lemma N holds in 890/890.
- 17 520 split families relabel to n′ points (the restricted case, Theorem R).
- 672 split families have excess 0 but U ≠ K.

**Why the route fails in the open case.**
- Saturated families (and G's PM cores: 0/3 653 have a split T-pair) almost always have o_P ≠ ∅.
- The o items couple Π to the rest through pairs inside K. There are many oP and Po arcs, and a Π
  item lies on a cycle of arcs labelled inside K for 249 of 323 T-pairs (`kcross.py`).
- So any degeneration that turns h on inside K, which is needed to see the α′/β′ meet matrices,
  lets Π items move at order 0. Any degeneration that keeps h = 0 inside K reduces to M_0, where the
  blocks are trivial.

### 7.4 (c) Base cases

- The base cases would only matter for the narrow o_P = ∅ subclass.
- Split families on n′ points are the restricted case. Theorem R's identity submatrix (the form
  q = Σ_P x^P) is a det-level certificate there.
- Split families with U ≠ K would need a det-level form of Corollary O1. I did not check this.
- Outcome of this round: **PROVED a subclass** (P6-det, o_P = ∅). Conjecture D′ stays **OPEN**,
  and its difficulty is entirely in the cross blocks of M_0.

## Files (`compute/calbet/i/`)

- Coordinator round: `blocks.py`, `kcross.py`, `p6det.py`.

- *Helpers.*
  - `icommon.py`: loaders and helpers (on top of `g/gcommon.py`).
  - `extract.py`: builds `data/sat.jsonl`, the 8 018 saturated families.
  - `extract_new.py`: builds `data/new_sat.jsonl` from the fresh `data/new_adv_*.jsonl`.
- *Lemma V and witnesses.* `lemmaV.py` (Lemma V); `testsets.py`, `ts_struct.py` (Remark W, pivot
  with modified witnesses).
- *Theorem D / D′.*
  - `m0test.py`: M_0(x).
  - `m0single.py`: M_0(x,w0).
  - `crit0.py`: D_0 acyclicity.
  - `census_d.py`: (D-wf), (D0), Theorem D.
  - `census_full.py`: Theorem D′, every x.
  - `m0retry.py`, `badx.py`: rechecks.
  - `fp_generic.py`: generic det on the pair-star space.
- *End to end.* `e2e_d0.py`, `e2e_full.py`, `e2e_new.py` (referee's `rgf`/`rmat` via `g/e2e.meet`).
- *Conjecture S and negative results.*
  - `allgood.py`, `mucount.py`, `frac12.py`, `conjS_new.py`: Conjecture S counts.
  - `swapstar.py`, `swapstar_all.py`, `swapfail.py`, `danger.py`: swapped star.
  - `twocyc.py`, `arctypes.py`, `aligned.py`, `stats.py`, `show.py`: structure.
  - `linpot.py`, `linpot2.py`, `edgedig.py`, `orders.py`, `mdtest.py`: negative results.
- *Logs.* `logs/` (JSON lines, family names only).
