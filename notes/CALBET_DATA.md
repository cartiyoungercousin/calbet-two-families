# Calbet two-families conjecture: computational track (general ground sets)

Statement and notation as in CALBET.md (k ranges over ALL of I). n = a+b-2, U_i = A_i ∪ B_i (|U_i| = n),
S_i = A_i\T_i, C_i = B_i\T_i. "Restricted" = all U_i equal. Code: `compute/calbet/b/`; every family
quoted below was re-checked by the naive independent checker `compute/calbet/check.py`.

**Outcome: EVIDENCE.** No counterexample. Max = f wherever the computation finished. In every computed
case, non-restricted families are strictly smaller than f, by 2 to 4. Every natural compression and the natural
projected-matrix argument FAIL on explicit small families (obstacles below).

## 0. Two reductions used throughout [proved by hand]

- (Monotonicity) Condition 2 only gets easier when an S_i or C_i grows with T fixed (W = A_i∩B_j grows,
  and "W ⊄ T_k" is upward closed). So on [N] with N ≥ n, exact sizes may be assumed and a family on [N]
  is a family on [N+1]: max(a,b,N) is non-decreasing in N. Private points are irrelevant.
- (Heredity) Every subfamily of a valid family is valid.

## 1. Exact maxima on general ground sets

Models: `gsat.py` (membership SAT, CaDiCaL; pair 0 fixed canonically, rows lex-decreasing,
columns lex-decreasing inside the blocks of pair 0: a valid lex-leader for the residual group),
`isat.py` (item SAT), `tcp.py` (CP-SAT over inside items with fixed outside items).

| (a,b) | N | max | non-restricted max | f | tag |
|---|---|---|---|---|---|
| (4,4) | 6,7,8,9 | 14 (m=15 UNSAT: 0.7s, 5s, 14s, 25s) | 11 at N=7,8,9 (m=12 UNSAT) | 14 | [computed, solver only] |
| (5,5) | 8 | 48 | — | 48 | [Theorem R] |
| (5,5) | 9 | ≥ 48; m=49 OPEN (TIMEOUT, see below) | ≥ 45; = 45 among families with ≤ 2 pairs off the core (§2) | 48 | [computed, solver only] |

- a = 4 rows agree with Theorem 4 (proved). They are solver checks, not new results.
- (5,5,9), m = 49: membership SAT ran > 1.1 CPU-hours locally (CaDiCaL 1.9.5) without an answer
  (a Kaggle batch with CaDiCaL 1.5.3, also (5,5,10) m=49 and (5,6,10) m=76, was still running at write-up); so did m = 48 restricted to non-restricted families. The same model needs
  25 s for (4,4,9). For a = 5 the S_m × S_N symmetry and the Bollobás-type counting make plain SAT
  hopeless; item SAT does not even refute the restricted (5,5,8), m = 49 in 170 s (CP-SAT: 2 s).
- (5,6), (5,7), (6,6) on N > n: not attempted beyond the t = 1 runs of §2 ((6,6) on N = n is Theorem R) (items: 25 200 for (5,5,10),
  34 650 for (6,6,11); pair conflicts ~10^8). **The general case a = 5 stays undecided by computation.**

## 2. Stability: non-restricted families lose a lot [computed, solver only]

Exact maxima on [n+1] with core X0 = [n] and exactly t "outside" pairs (U_i ≠ X0), all inside
families allowed (CP-SAT over the inside items, outside items fixed up to symmetry; `tcp.py`;
cross-checked against `tout.py` membership SAT for (4,4)):

| (a,b) | f | t = 1 | t = 2 | other |
|---|---|---|---|---|
| (4,4) | 14 | 10 | 11 | t = 3..6: 9, 9, 10, 9 |
| (4,5) | 20 | 18 | 17 | |
| (4,6) | 27 | 25 | | |
| (4,7) | 35 | 33 | | |
| (5,5) | 48 | 45 | ≤ 45 (inside ≥ 44 INFEASIBLE for all 930 orbit pairs) | |
| (5,6) | 75 | ≤ 74 if the outside point is in S_o or C_o; T orbit UNKNOWN (CP-SAT timed out at 6000 s, no solution with ≥ 74 inside found) | | |
| (5,7) | 110 | ≤ 109 if the outside point is in S_o or C_o | | |

- Outside items fall into 3 orbits by the label (S, T or C) of the outside point in o. For (5,5) the S/C
  orbits give exactly 45 and the T orbit ≤ 45 (inside ≥ 45 INFEASIBLE, 219 s). The a = 5 runs use two extra valid cuts: inside pairs ≤ f
  (Theorem R) and pairs with a fixed T ≤ C(n−2, a−2) (Bollobás for (S_i, C_i)).

- Adding ONE outside pair to Calbet's extremal family forces deleting at least 5 / 3 / 4 of its pairs
  for (4,4) / (4,5) / (5,5) (exact over all 540 / 1470 / 4480 outside items; `addout.py`), giving
  valid non-restricted families of sizes 10, 18, 45 (`data/addout_*.json`).
- Search for near-counterexamples (task 3): annealing, greedy + perturbation of the extremal family
  (~1200 families on N = n+1..n+3) never produced a non-restricted family larger than the exact values
  above; the best non-restricted (5,5) family found has 45 pairs (f − 3).
- So, in all computed cases, **every family of size f is restricted**: (4,4) for N ≤ 9, and (5,5,9)
  among families with ≤ 2 pairs off the most common U. The
  only "unusual" extremal structures are restricted ones: (4,4,6) has a unique optimum (Calbet's),
  but (4,5,7) has ≥ 27 non-isomorphic optima and (4,6,8) ≥ 5, some with 4 resp. 5 distinct T's
  (Calbet's example has a−1 = 3). A proof via uniqueness of the extremal family cannot work for b > a.

## 3. Compressions (task 2): all natural candidates fail [computed exact, certificate = explicit families]

Each counterexample below is a valid family (checker) whose image is invalid (checker), or a stuck state.
1. Simultaneous shift s_{y→x} (relabel y as x in each pair with y ∈ U_i, x ∉ U_i): fails on a 2-pair family,
   (4,4,7): (S,T,C) = ({0,6},{2,5},{3,4}), ({0,5},{4,6},{1,2}); shift 2→3 gives A_0∩B_1 = {6} ⊆ T_1.
   Only 27 of 80 random shifts of a non-restricted (4,4) optimum stay valid.
2. Merging two points (N = n+1, merge n→y where all outside pairs miss y): fails on a 3-pair family,
   (4,4,7): ({4,5},{1,2},{0,3}), ({2,3},{1,6},{4,5}), ({0,5},{1,4},{2,3}); merge 6→0 creates T = {0,1} = A_2∩B_0.
   58 of 255 random two-group families fail.
3. Single-pair moves toward a core (replace one pair by ANY item with fewer points outside X0, keeping
   validity), for every 6-subset X0 of the support: the (4,4,7) non-restricted optimum (9 pairs on [6] + 2
   outside, `data/nr_a4_b4_N7_m11.json`) is stuck for all 7 cores. Any compression must move many pairs
   at once; since |F| ≤ f is all that is needed, a compression lemma is as strong as the conjecture.

## 4. The projected (subspace) Theorem R fails as stated [proved by hand; computed]

Natural matrix (`projrank.py`): generic v_x ∈ K^n, char K = 2, q = Σ_{P∈𝒯} λ_P v_P,
M_ij = ⟨q ∧ v_{S_j}, v_{C_i}⟩. rank M ≤ g(n,a−2) = f by Lemma R, so "M nonsingular for every valid
family" would prove the conjecture. Support: M_ij ≢ 0 iff some P ∈ 𝒯 has P, S_j, C_i pairwise disjoint.
- **It is false.** (4,4) on 7 points: (S,T,C) = ({0,4},{1,2},{5,7}), ({2,6},{5,7},{0,4}), ({5,7},{0,1},{2,6}).
  Each nonzero entry is a single Plücker term, and M = [[α,β,0],[0,γ,α],[γ,0,β]] with
  α = λ_{12}[012457], β = λ_{01}[012567], γ = λ_{57}[024567]. So det M = 2αβγ = 0 in char 2, identically.
  The support digraph is a 3-cycle whose arcs reuse the diagonal Plücker terms. A (5,5) analogue
  exists on 9 points (`data/cyc_a5_b5_N9_m3_L3.json`). 2-cycles exist (m = 3) but stay nonsingular.
- Yet M had full rank on all ~1150 random valid families (`stress_proj*.py`: greedy on N = n+1..n+3,
  and perturbed extremal families up to 48 pairs, incl. the 45-pair non-restricted one). Singularity
  needs this special cyclic configuration. A repaired argument must kill cyclic cancellations
  (other test vectors than v_{S_j}, v_{C_i}); the plain support structure is not enough.

## 5. What a proof must handle (obstacle)

- Pure Bollobás stability is too weak. Non-restricted (3,b) Bollobás systems of size C(n,3) − 3 exist
  (delete the 4 triples inside a 4-set R ⊆ [n], add (S', (X\R) ∪ {z}) for one S' ⊂ R) [proved by hand],
  while the true non-restricted loss is driven by the T-conditions.
- The data suggest a "gap" lemma [heuristic]: non-restricted ⇒ |I| ≤ f − δ(a,b), δ ≥ 1. Observed losses:
  3 for (4,4) (all N ≤ 9), 2 for (4,5..7) at t = 1, and 3 for (5,5,9) at t ≤ 2.
  Together with Theorem R, such a lemma proves the conjecture. It is not proved. The hard part is many
  pairs spread over many different U's (large t), which no computation here reaches.

## Files (compute/calbet/b/)
gsat.py, isat.py, tcp.py, tout.py, nrmax.py (exact); anneal.py, ils.py, randfam.py (heuristic);
projrank.py, support.py, cyc.py, stress_proj*.py (projection); compress.py, merge_test.py, addout.py,
enum_opt.py (structure); logs/ and data/ hold every run (JSON lines, no paths).
