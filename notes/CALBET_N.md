# Calbet round N: the global-hyperplane certificate, its linear-pencil form, and a local corank lemma

Tags: [hand] proof by us, not refereed; [computed] exact or randomised computation as stated; [open].
Code and logs: `compute/calbet/n/` (`py -3.14`, GF(2¹⁶) arithmetic from `referee4/r4lib.py`).

Source of the idea: an external note, "A global symplectic-hyperplane reduction for the perfect-matching
blocker" (written against brief V3), proposed the certificate of §1 (its Conjecture 8.1). It did not test
it. Everything below §1 is ours.

## 0. Headline
- The external hyperplane certificate D_F(λ, ℓ) is nonzero on every perfect-matching family on n+1 points
  that we have [computed]. That is 26 915 saturated families plus the hard families: those where D′ fails at
  one pair (5,8), at two pairs (6,7), at the max-Π/max-split pair (5,8), and the 40 big (5,6) families.
- It survives drastic specialisation. Pair weights λ ≡ 1 suffice, and ℓ can be supported on one point per
  pair. Exhaustively, every hard family has a pair {x, y} with det(s·E_x + t·E_y) ≢ 0 [computed]. With
  λ ≡ 1 the certificate is a single linear matrix pencil H(ℓ) = Σ_x ℓ_x E_x (§2). This is a cleaner
  target than D′: no T-pair has to be chosen, and there are no β-ratios.
- Lemma N1 [hand]: corank E_x = |Π_{P(x)}|, with explicit kernels. Consequently the lowest-order term of
  the pencil at x is a p×p 0/1-structured determinant (§3).
- The resulting local test at x fails exactly at the points where D′ fails in the hard families [computed].
  So, like D′, the local route needs a global choice of point. **Not a proof.** The open problem is now:
  prove that the matrix space span{E_x} contains a nonsingular matrix (Conjecture N).

## 1. The certificate (from the external note; implication re-checked)
Setting: |X| = n+1, U = X, the T-graph is a perfect matching (so N = |X| is even). For λ_P (P ∈ T) and
ℓ ∈ F^X with Σℓ_x = 1, in characteristic 2:
- h(P) = λ_P(1 + ℓ_u + ℓ_w) for P = {u,w} ∈ T;
- h(u,w) = ℓ_u λ_{P(w)} + ℓ_w λ_{P(u)} otherwise.

h is alternating, and its row sums vanish, so by Lemma V (refereed) with v = 1:
det H(h) ≢ 0 ⇒ Lemma N ⇒ m ≤ f. Here H_ii = h(T_i), H_ij = h(A_i ∩ B_j) on 2-arcs, and 0 otherwise.

Tests [computed; `hyperplane.py`, 6 random points over GF(2¹⁶)]:
| data | families | D_F ≠ 0 | full cycle space ≠ 0 (control) |
|---|---|---|---|
| `i/data/sat.jsonl` + `new_sat.jsonl` (saturated, pm, n+1) | 26 915 | 26 915 | 26 915 |
| D′ fails at both orientations of one pair, (5,8), m = 117, 114 | 2 | 2 | 2 |
| D′ fails at 4 orientations, (6,7), m = 128 | 2 | 2 | 2 |
| D′ fails at max-Π/max-split pair, (5,8), m = 79 | 1 | 1 | 1 |
| big (5,6), m up to 69 | 40 | 40 | 40 |

A nonzero value is an exact certificate for that family (so these families satisfy m ≤ f, as already known).

## 2. Linear-pencil form (λ ≡ 1)
With λ ≡ 1 and σ = Σℓ, h(u,w) = ℓ_u + ℓ_w + σ·[uw ∈ T]. Row sums: (N−2)ℓ_u + 2σ = 0 since N is even
[hand]. In characteristic 2 σ + ℓ(T_i) = ℓ(X ∖ T_i), so
- H(ℓ)_ii = ℓ(X ∖ T_i), H(ℓ)_ij = ℓ(A_i ∩ B_j) on 2-arcs, with ℓ(Z) := Σ_{z∈Z} ℓ_z;
- homogeneous, so the constraint Σℓ = 1 can be dropped;
- H(ℓ) = Σ_x ℓ_x E_x, where E_x is 0/1: (E_x)_ii = [x ∉ T_i], (E_x)_ij = [x ∈ A_i ∩ B_j] on 2-arcs.
- Σ_x E_x = 0 (each diagonal gets N − 2, each 2-arc 2).

**Conjecture N** [open]: for every valid perfect-matching family on n+1 points, span{E_x : x ∈ X} contains a
nonsingular matrix (over a large field of characteristic 2). By Lemma V this implies D′'s conclusion
(the bound), with no choice of pair.

Specialisations [computed; `hyper_variants.py`, `hyperB.py`, `support.py`, `pairs.py`]:
- B (λ ≡ 1, ℓ generic): nonzero on all hard families and all 40 big (5,6).
- Bp (ℓ on one point of each pair): nonzero on all of them.
- Two-point support: every hard family has working pairs {x,y} (11–22 of 66), never a T-pair in the
  D′-failing families. Exhaustive over pairs.
- GF(2) points only (λ ≡ 1, ℓ ∈ {0,1}^X): **fails** exactly on two (5,6) families (0 of 512 odd sets work).
  So the field extension is needed.
- λ generic, ℓ ∈ {0,1}^X: sampled only; inconclusive.

## 3. Lemma N1 (corank of E_x) [hand; checked on all test families by `local.py`]
Fix x, P = P(x). The classes
- Π = {i : T_i = P},
- α = {i : x ∈ A_i ∖ T_i},
- β = {i : x ∈ B_i ∖ T_i},
- o = {i : x ∉ A_i ∪ B_i}

partition I, because Y_i = A_i ∪ B_i misses exactly one point.

**Lemma N1.** rank E_x = m − |Π| over every field. The right kernel is {v : v_β = v_o = 0,
v_α = N_{αΠ} v_Π}, and the left kernel is {u : u_α = u_o = 0, u_β = N_{Πβ}ᵀ u_Π}. Here N_{αΠ} (resp. N_{Πβ})
records the 2-arcs α → Π (resp. Π → β) whose label contains x.

*Proof.*
- An off-diagonal 1 at (i,j) needs x ∈ A_i and x ∈ B_j, so i ∈ Π ∪ α and j ∈ Π ∪ β.
- If i ≠ j are both in Π, then A_i ∩ B_j ⊇ T_i ∩ T_j = P. A 2-arc would have label P = T_i, which validity
  forbids. So the Π×Π block is 0, including its diagonal.
- Rows β ∪ o are unit rows e_i, so v_β = v_o = 0.
- Rows α read v_i + Σ_{j∈Π} (E_x)_ij v_j = 0, which forces v_α.
- Rows Π meet only columns in β (where v = 0), so they impose nothing.
- The left kernel is symmetric: α- and o-columns are unit columns. ∎

**Consequence (lowest-order term).** For any E′,
det(E_x + tE′) = κ_x · t^p · det(Lᵀ E′ R) + O(t^{p+1}), with p = |Π| and κ_x ≠ 0. Here L, R are the
kernel bases above (choose P, Q invertible with P E_x Q = I ⊕ 0). Since Lᵀ E_x R = 0, the local matrix is
Q_x(ℓ) = Σ_{y ≠ x} ℓ_y Q_{x,y}, with Q_{x,y} = Lᵀ E_y R (p×p, entries in GF(2)).
So: if some x has Q_x(ℓ) generically nonsingular, Conjecture N holds for the family.

For p = 1, Q_{x,y} is the parity of the 1s of E_y in supp L × supp R, where
- supp L = {π} ∪ {β-items reached by an x-arc from π},
- supp R = {π} ∪ {α-items with an x-arc to π}.

**Local test results** [computed; `local.py`]:
| family | points failing the local test |
|---|---|
| (5,8) m = 117, 114 (D′ fails at pair {0,1}) | x0, x1 (p = 1): exactly the D′ failures |
| (6,7) m = 128 (D′ fails at 4 orientations) | 3 of those 4 points (p = 1) |
| (5,8) m = 79 | x1 (p = 38) |
| big (5,6), 40 families | none |

Bulk over the 26 915 saturated families: every family has a passing point; 26 911 pass at every point, 3 fail at one point, 1 at two points (p = 2–4 at the failures; `logs/localbulk_*.log`).

## 4. What this does and does not give
- **New and provable:** Lemma N1, the pencil form of the certificate, and the explicit p×p local matrices
  Q_{x,y} over GF(2).
- **Strong evidence:** Conjecture N holds on all data, including every family where D′ fails at some pair.
- **Still open:** the global choice.
  - The local test at x behaves like D′ (it fails at the same p = 1 points).
  - Proving Conjecture N through the local test needs a "some point works" statement, which is K-two in
    another form.
  - A genuinely global proof would bound the commutative rank of span{E_x}, for instance by excluding
    shrunk subspaces (U with dim Σ_x E_x U < dim U) and handling the commutative/noncommutative gap in
    characteristic 2.
- Nothing here touches gap 2 (compression for |X| ≥ n+2).

## 5. Files
- `hyperplane.py`: D_F and the cycle-space control.
- `hyper_variants.py`: specialisations A–D.
- `hyperB.py`: the λ ≡ 1 pencil and its supports.
- `support.py`: least support size of ℓ.
- `pairs.py`: two-point pencils, exhaustive.
- `corank.py`, `local.py`: Lemma N1 checks and the local test.
- Logs are in `logs/`. `chunks/` is a split copy of `i/data/*sat*.jsonl` (regenerable; not committed).
