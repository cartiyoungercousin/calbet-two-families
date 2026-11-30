# Calbet two-families conjecture: Hole 1 (perfect-matching obstruction), agent K

Notation as in CALBET_I.md. |X| = n+1 = a+b−1 (a+b odd), 𝒯 a perfect matching (PM) of X,
U = X. **Strong model**: items (A,B) with A∩B ∈ 𝒯 and |A∪B| = n; a family is *strong-valid* if for
all i ≠ j, |A_i∩B_j| ≥ 2 and A_i∩B_j ∉ 𝒯. When every PM edge occurs as a T (Hole 1), strong-valid
= valid; in general strong-valid ⇒ valid, and every proof device of CALBET_I (Lemma V, Theorems D,
D′) only uses the strong conditions, so it applies to every strong-valid family, with or without all
T's present. Code: `compute/calbet/k/`. Tags: [proved by hand], [computed exact], [heuristic].

## Round 5 (coordinator: spaces of singular matrices) — summary first

Setting: det M_0(x) = det D_α det D_β det S(a′), S(a′) = Σ_{w∈K} a′_w N_w, N_w = S(e_w) (one generic β).
`pencil.py` computes the N_w exactly over GF(2^16) for every failing orientation and classifies
span{N_w} (detector validated: a random pencil is nonsingular, the 3×3 alternating pencil is
reported primitive, a planted (3,2) compression is found).

1. **Every failure is a compression space; none is primitive** [computed]. Corank of S is always 1.
   | failures | |Π| | common right / left kernel | compression (dim V, dim W) | coordinate? |
   |---|---|---|---|---|
   | |Π| = 1 (all K-failures, (5,8) m = 117, 114, (6,7) m = 128, 220) | 1 | yes / yes | (1, 0) | yes |
   | agent I's 7 (4,5) single-orientation failures | 3–5 | **no / yes (dim 1)** | (2,1), (3,2) | V yes, W no (left-kernel type) |
   | (5,8) m = 79 saturated | 38 | no / no | (35, 34) | **yes: I = J ∪ {p}, |I| = 35, |J| = 34** |
   | multi-Π growths (`data/multipi_failures.jsonl`: (5,8) t = 38, 41; (6,7) t = 54–64) | 38–64 | no / no | (14,13) … (30,29) on supports | **yes on supports: I = J ∪ {p}** |
   So two types occur: **type L** (a common left kernel vector, only in the small (4,5) single-orientation
   failures) and **type A** (a coordinate compression: S[Π∖J, J ∪ {p}] ≡ 0 for a Π item p and a set
   J ⊆ Π∖{p}; every double failure found is of this type, with the **same p for both orientations**).
2. **Combinatorics of type A** [proved by hand]. With rows/columns ordered (J, p, rest), S has the
   block form [[S_JJ, S_Jp, *], [0, 0, *], [0, 0, *]]: no net walk from p or from Π∖(J∪{p}) ends in
   J ∪ {p}. In particular S_pp ≡ 0, and **S_pp is the Schur scalar of the sub-family (F∖Π_P) ∪ {p}**
   (a diagonal Schur entry only sees p's row/column and the α∪β block). Hence:
   **Lemma K4.** If D′ fails at both orientations of P through type-A compressions with the same p,
   then (F∖Π_P) ∪ {p} is a counterexample to Conjecture K at P.
   **Corollary.** At (5,6), (4,5), (4,7) (Conjecture K exact), no T-pair can fail at both orientations
   through same-p type-A compressions. So a (5,6) double failure, if any, must be of type L at some
   orientation or use different p's — neither was ever observed at (5,6).
   *Caveat*: S_pp ≡ 0 alone is far from sufficient. Allowing arbitrary extra Π items and imposing only
   the two diagonal conditions makes (5,8) two-pair instances FEASIBLE, but the solution found
   (m = 28) satisfies D′ at every orientation. The off-diagonal conditions S[Π∖J, J∪{p}] ≡ 0 are
   essential, and encoding them needs products of up to four item literals (not done).
3. **Walks at |Π| = 1** [computed] (`walks.py`). In every K-failing configuration found, each label
   w ∈ K is the x-label of **exactly one** ratio-1 closed walk through p (a bijection K ↔ walks: S-labels
   by β-walks, C-labels by α-walks, r_p, r̄_p and one or two more by α→β walks), and the only other
   terms are pairs of equal monomials at the label r̄_p. For the "transversal" p (S_p meets every other
   pair once) there are no other terms at all, and only this pattern admitted two failing pairs at (6,7).
   Each walk item is a one-swap neighbour of p (Lemma K2: T_j ⊆ {u, v, r_p}), so a failing pair
   consumes about n − 1 near-copies of p. I found no counting contradiction for three pairs: at (6,7)
   two pairs share the 20-item core without conflict, and the three-pair exclusion is still only computational.
4. **(5,6) CP-SAT with t_P ≥ 2 for all P** (sound: families with some t_P = 1 have m ≤ 75 by K1′):
   final after 7200 s (4 workers): incumbent 66, **bound 84**. It does not help: the bound is worse than 79.
- **Sharpest statement now:** *every double failure is a same-p type-A compression* (true in all data).
  With Lemma K4 this would reduce K-two to a |Π| = 1 statement. That statement is exact at (6,7) only
  when the failing pairs have |Π| = 1 (§2.5), because cutting Π at several pairs at once changes the
  α/β sets of the others.

## Round 4 (coordinator: Lemma K-two, i.e. D′ fails at ≤ 2 T-pairs) — summary first

- **Status: K-two is not proved and I see no counting proof of it.** Findings:
  1. *What failure looks like* [computed]. In every generic failure found, the Schur complement S on Π
     has corank exactly 1. In all constructed (5,8)/(6,7) failures, some Π item p has S_pp ≡ 0 (the
     "zero diagonal": every label's ratio-1 excursions cancel σ). **This is not necessary**: in 4 of
     agent I's 7 single-orientation (4,5) failures no diagonal entry, row or column of S vanishes
     (`schurdiag.py`, `data/I_nonsat_failures.jsonl`).
  2. *The only clean necessary condition I can prove* [proved by hand, from Theorem D]: if D′ fails at
     both orientations of P = {x,x′} then, for every w0 ∈ K, both D_0(x,w0) and D_0(x′,w0) contain a
     directed cycle; in particular every pair {x,w0}, {x′,w0} labels an a-arc lying on a cycle.
     **This condition cannot give K-two**: the D-resistant (5,6) families of §1.3 (m up to 59, saved
     ones m = 39, 50) satisfy it at all 10 orientations of all 5 pairs simultaneously, yet D′ holds in
     them. Any counting argument must use the algebra (β-ratios / corank), not label patterns of this kind.
  3. *Exact three-pair search with several Π items* [computed exact, CP-SAT]: `conjKkx.py` lets every
     constrained pair carry arbitrarily many Π items, failing through a zero Schur row of its designated
     p (no arcs from that pair's α/β items into the extra Π items). (6,7), all 24 failing (p1,p2) orbits
     × 100 random K-failing p3 each: **2 400 / 2 400 INFEASIBLE** (CP-SAT); CaDiCaL re-check of 4 starts
     (0, 7, 14, 21; same 400 instances): 400 / 400 INFEASIBLE. This is a sample (≈ 9% of the p3's), and the
     zero-row mechanism is only one way to fail; so it is evidence for K-two at (6,7), not a proof.
     A fully exact multi-Π encoding (det of an r×r Schur complement ≡ 0) needs products of up to 2r
     item literals per monomial key and was not feasible.
  4. *(5,6)*: no pair fails at both orientations in any construction (Conjecture K exact; adding a
     second Π item to the 4 one-orientation-failing seeds never gives a double failure, 776 tries).
- **D″ (two-pair degeneration)** [computed exact]. h = Σ_{Q ⊆ X∖(P0∪P1)} β_Q tri(x0′;Q) + ε Σ_w a_w C4(x0,w,w̄,x0′)
  + δ Σ_w b_w C4(x1,w,w̄,x1′) (a sum of cycles; P0, P1 get order ε, δ). Coefficients of det H(h)
  (`dpp.py` full interpolation; `dpp_trunc.py` exact truncated series):
  | family | (x0, x1) | t_P0, t_P1 | minimal support | coeff. at (t_P0,t_P1) |
  |---|---|---|---|---|
  | (6,7) core m = 20 (D′ fails at P0, P1) | (0,2), (1,3) | 1, 1 | {(0,2),(1,1)}, {(0,3),(1,1)} | ≠ 0 |
  | (6,7) saturated m = 128, both families (D′ fails at P0, P1) | (0,2), (1,3), (2,0) | 1, 1 | (1,1) and (0,2) or (0,3) minimal | ≠ 0 |
  | (5,8) saturated m = 79 (D′ fails at P0) | (0,2) | 38, 11 | {(38,11)} only | ≠ 0, unique leading |
  | same | (1,6) | 38, 14 | {(36,13),(37,12)} | ≠ 0 but **not** leading |
  So the ε^{t0}δ^{t1} coefficient was nonzero in every test, and with δ ≪ ε (valuation v(δ) > v(ε))
  it is the leading term on the (6,7) examples and on (5,8) (0,2); but cross-pair cycles can push the
  order **below** (t0,t1) (the m = 79, (1,6) case), so the order count of Lemma D2 does not extend to
  two pairs as it stands. D″ is a plausible replacement certificate at a D′-failing pair, not a theorem.

## Round 3 (coordinator: is D′ itself true?) — summary first

- **D′ can fail at two T-pairs at once** [computed exact, two solvers, two independent
  implementations]: at (6,7) there are strong-valid configurations with |Π_{P1}| = |Π_{P2}| = 1 in
  which det M_0(x) ≡ 0 at all four orientations of P1, P2 (`conjK2.py`: 24 of the 446 orbit
  representatives of (p1, p2) FEASIBLE, CP-SAT and CaDiCaL agree on all 446;
  all 24 have p1 in the "transversal" orbit S_p1 = {4,6,8,10}, r = 2). Extending by items that are
  o for both pairs gives **saturated Hole-1 (6,7) families, m = 128 (two of them), in which D′ fails at
  4 of the 12 orientations**; D′ holds at the other 8 and generic Lemma N holds
  (`data/dprime_fail_two_pairs_6_7.jsonl`; referee-4 `M0` and agent I's `m0test.M0` agree).
- **At (5,8) no two pairs can fail together in this way** [computed exact]: all 22 (p1,p2) orbits
  INFEASIBLE (CP-SAT, CaDiCaL), also with arbitrarily many extra Π_{P1} items (zero-Schur-row variant).
- **No third pair** [computed exact, CP-SAT; CaDiCaL re-check on 4 starts, see §2.5]: for every one of
  the 24 failing (p1, p2) orbits at (6,7) and every compatible K-failing p3 at a third pair
  (1 111–1 178 candidates each, 27 084 solves), there is no configuration with |Π| = 1 at the three
  pairs and D′ failing at all six orientations (`conjKk.py`). So with |Π| = 1 at the failing pairs,
  D′ fails at **at most two** T-pairs at (6,7), and at most one at (5,6) (Conjecture K) and (5,8)
  (conjK2). No family found where D′ fails at every orientation.
- **Selection rules refuted** [computed, two implementations]: a *saturated* Hole-1 (5,8) family,
  m = 79 (`growKeep.py`), where D′ fails at both orientations of P0 although P0 has the **most Π items**
  (t = 38 vs ≤ 14) **and the most split positions** (34 vs ≤ 33). Saturated single-pair failures also at
  (5,8) m = 117, 114 and (6,7) m = 220.
- **Heuristic local search** (`advD.py`, generic nullity of M_0 at the other orientations; moves on
  o_{P0} items, or on all items keeping P0's failure): no new failing orientation from three starts.
  The exact construction above found what local search could not.
- **Reading.** "D′ fails at most at one pair" is false at (6,7). Every failure seen has nullity 1 at
  its pair and comes from a Π item whose Schur row/diagonal cancels; the failing pairs always had
  small |α|+|β| relative to the others in the extended families (split 14 vs ≥ 66 at (6,7), but not at
  the m = 79 (5,8) example). D′ (some x) is still unrefuted; whether it can fail everywhere is the
  open decisive question. Generic Lemma N held in every family constructed.

## Round 2 (coordinator: Conjecture K, general |Π|, (5,6) bound) — summary first

- **Conjecture K is FALSE in general** [computed exact, two solvers, verified independently]:
  at (5,8) and (6,7) there are strong-valid configurations with Π_P = {p} where det M_0(x) ≡ 0 AND
  det M_0(x') ≡ 0 (generic a′, β). Extending by o_P items gives **saturated Hole-1 (5,8) families,
  m = 117 and 114, in which D′ fails at both orientations of one T-pair** (it holds at the other 10
  orientations; generic Lemma N holds). So the per-P / per-orientation route (and induction on |Π_P|
  at a fixed P) cannot prove D′; I's "every x in every saturated family" observation is refuted.
  `data/dprime_fail_both_orient_5_8.jsonl`.
- **Conjecture K is TRUE at (4,5), (5,6), (4,7)** [computed exact: CP-SAT and CaDiCaL (pysat) both
  INFEASIBLE on every Π-orbit]. Consequence at (5,6) [proved from it]: **every strong-valid (5,6) PM
  family has m ≤ 74 + min_P t_P** (Lemma K1′, §2.4).
- **The β ≡ 1 form of Conjecture K is false already at (5,6)** (an explicit 11-item configuration
  fails both orientations at β = 1 but not generically). Any proof of the |Π| = 1 case must use the
  β-ratios, not just parities; the GF(2) form D′₂ must likewise be read globally (some P), not per P.
- **(5,6) bound:** still ≤ 79 (best CP-SAT bound overall). Final, after the full 4 h each (3 workers):
  K1′ + Aut(PM) symmetry breaking: incumbent 69, **bound 82**; K1′ without symmetry breaking:
  incumbent 69, **bound 83** (`logs/cpsym_5_6_k1novc.json`, `logs/cpsym_5_6_k1plain.json`). Not settled.

## Headline

**OPEN: sharpest remaining statement is** Conjecture D′₂ (§3), the GF(2) parity form of D′:
*every Hole-1 family has an orientation x and a set Z ⊆ X∖P(x) for which the digraph D(x,Z) has an
odd number of cycle covers.* It implies D′, so it would close Hole 1. It holds for some x in all
26 915 stored saturated families (8 018 + 18 897).

(5,6) is **not** settled. For Hole-1 families at (5,6), 69 ≤ max ≤ 79 (f = 75); see §1.

## 0. f(5,6)

f(5,6) = C(7,3) + 2·C(5,2) + 4·C(3,1) + 8·C(1,0) = 35 + 20 + 12 + 8 = **75** [checked by hand and
`pmlib.f_ab`]; also 75 = C(7,3) + 2 f(4,5) = 35 + 2·20.

## 1. Track A: the smallest open case (5,6) on 10 points

Model (`pmlib.py`): fixed PM {2k,2k+1}; 1 400 candidate items (5 T × 8 r × C(7,3) splits);
113 700 strong conflicts. "allT" adds: every PM edge occurs as a T (Hole 1 proper).

### 1.1 Exact results and bounds [computed exact unless noted]

| quantity | value | method |
|---|---|---|
| (4,5) sanity: max strong-valid PM family, plain | 20 = f (restricted family, one r) | CP-SAT OPTIMAL 0.1 s; HiGHS agrees |
| (4,5) max with allT (Hole 1) | **17** | CP-SAT OPTIMAL 0.3 s; HiGHS MIP OPTIMAL (2 003 nodes) |
| (5,6) r-class (all items r = z, 140 items) | 75 = f | CP-SAT OPTIMAL (Theorem R is tight) |
| (5,6) class {x ∈ S} | 27 = f(4,6) | CP-SAT OPTIMAL (the reduction bound is tight) |
| (5,6) max with allT, lower bound | **≥ 69** (found ≥ 20 times, all literally valid) | CP-SAT, random weights (`genbig.py`, `data/big_5_6.jsonl`) |
| (5,6) max with allT, upper bound | **≤ 79** | CP-SAT bound (8 workers, ~40 min, stalled at 79 after 44 s); HiGHS MIP root 80.0 |
| (5,6) LP with all proved class cuts (§1.2) | 90 | HiGHS; the cuts n_x ≤ 27 give exactly 3m ≤ 270 |

- Every 69-family found is *nearly restricted*: 68 items share one r = z, plus one item whose T is
  the PM edge containing z. So the allT optimum sits right next to Theorem R's extremal families.
- The plain strong model has max ≥ 75 (restricted families), so (5,6) Hole 1 is exactly as hard as
  showing a strong-valid PM family cannot beat a restricted one.

**Not settled.** No solver run proved max ≤ 75; see 1.3 for the runs still open at write-up.

### 1.2 Proved cuts (all are valid inequalities for every strong-valid family)

1. **Class reductions** [proved by hand]. For disjoint Z_S, Z_C ⊆ X, the items with Z_S ⊆ S_i and
   Z_C ⊆ C_i give, after deleting Z_S from A and Z_C from B, a valid (a−|Z_S|, b−|Z_C|) family (all
   cross intersections and T's are unchanged). So the class has ≤ f(a', b') items whenever
   min(a',b') ≤ 4 (Theorem 4, Bollobás), or when r is also fixed (Theorem R), or ≤ C(|S'|+|C'|,|S'|)
   when T is also fixed (Bollobás). `cuts.py` (6 695 cuts at (5,6)).
2. **Theorem U cuts** (`thmU_cuts`): items with T ∈ 𝒯' and r ∉ ∪𝒯'. They never bind here.
3. **Lemma K1 (apex triangles)** [proved by hand]. For every T-pair P = {x,x'}:
   **m − t_P ≤ f**, where t_P = #{i : T_i = P}. Hence m ≤ f + min_P t_P.
   *Proof.* h := Σ_{Q ∈ 𝒯, Q ≠ P} β_Q (1_Q + 1_{x'q} + 1_{x'q̄}) is a sum of triangles, so h ∈ 𝒵.
   On F' = {i : T_i ≠ P}: diagonals h(T_i) = β_{T_i} ≠ 0; a nonzero off-diagonal entry needs a label
   in supp h ∖ 𝒯 = {x'u}, so the arc goes from an item with x' ∈ A to one with x' ∈ B. A path of
   two such arcs passes an item with x' ∈ A∩B = T, i.e. T = P, which is excluded. So H(h) is
   triangular with nonzero diagonal; Lemma V and Lemma 1 + (G3) + Lemma R give |F'| ≤ f. ∎
   (This is the Q♯⁺ mechanism with P as the free pair of F'.) *Computed check* (`k1check.py`, referee-4
   `H_matrix`): h ∈ 𝒵, and the matrix is triangular with det ≠ 0 in 420 / 420 (family, P) cases.
4. **Theorem-D vertex-cover cuts** (`d0cuts.py`) [proved by hand, from Theorem D]. For (x,w0), the
   a-arcs of D_0(x,w0) go from Ta = {α : w0 ∈ A} ∪ {Π : w0 ∈ S} to Hd = {β : w0 ∈ B} ∪ {Π : w0 ∈ C},
   and Ta ∩ Hd = ∅. If R meets every a-arc between compatible items, D_0 of F − R has only b-arcs,
   so it is acyclic; Theorem D gives |F − R| ≤ f. Minimum-weight R is a min s-t cut.
   - These cuts, iterated as LP separation (8 rounds), leave the LP at 90 (`sepLP.py`).

### 1.3 Certificate-resistance search

A family with m ≥ f+1 must defeat **every** proved certificate. Encoded in CP-SAT (`feasD0.py`):
"D_0(x,w0)|_F has a directed cycle" ⇔ some nonempty Y ⊆ F where every vertex has an out-neighbour
in Y (one Y per certificate).
- (D) all 80 Theorem-D certificates (x,w0); this already forces saturation (each {x,w0} labels an
  a-arc);
- (E) [option] the 544 perfect matchings μ of X disjoint from 𝒯 (Theorem C with E = μ, i.e. G's
  E-PM / I's Conjecture S certificate).

Results [computed exact]:
- (4,5), m ≥ 21 with (D): INFEASIBLE in 6.6 s. (This case is already Theorem 4.)
- (4,5) D-resistant families exist with m = 13, 14, 15 (OPTIMAL in ≤ 5 s); m ≥ 16 UNKNOWN (90 s).
  The 13-family was checked independently with the referee-4 `D0_digraph`: 0 of 56 pairs acyclic.
  D′ holds for every x in it.
- (5,6) D-resistant families exist with m = 39 and m = 50 (`data/dres_5_6.jsonl`). Both satisfy D′
  for every x and generic Lemma N, and both are μ-certified (7% of μ good for the 50-family).
- (4,5) with (D)+(E): m ≥ 7, 9, 11, 13 are all UNKNOWN after 80–500 s, so D+E-resistant
  families are at least very rare.
- (5,6) maximising m over D-resistant families: incumbent **59** after 450 s (the 39- and 50-families
  are saved); the CP-SAT bound stalled at 93. So Theorem D alone leaves a large resistant region.
- (5,6) m ≥ 76 with (D): UNKNOWN after ~95 min (4 workers). With (D) plus 150 of the 544 μ:
  UNKNOWN after ~60 min (3 workers). Both runs were stopped.

## 2. Track B: structure of M_0 and partial results

### 2.1 Schur form [proved by hand]
On the hard items, with D_α = diag β_T, D_β = diag β_T and β→α entries dropped, the α∪β block is
upper triangular. So, with X̃_α = X_α D_α⁻¹ and X̃_β = D_β⁻¹ X_β:

  det M_0(x) = Π_{α∪β} β_T · det S,   S = [I | X̃_α] · Y · [I ; X̃_β],

where Y is the (Π∪α) × (Π∪β) matrix of x-arcs (entries a'_u), with σ·I on Π×Π. Hence
S = σI + X̃_α Y_αΠ + Y_Πβ X̃_β + X̃_α Y_αβ X̃_β = Σ_u a'_u (I + L_u). **Conjecture D′ says that the
pencil span{I + L_u : u ∈ K} over K(β) contains a nonsingular matrix.** Cauchy–Binet over S's three
factors gives the expansion along the three classes that the brief asked for. Every term is a
routing: some Π items leave through α (minor of X̃_α), the x-arcs match tails to heads (minor of Y),
and others return through β (minor of X̃_β). The obstruction is cancellation between routings that
share an x-label u, as the examples below show.

### 2.2 The case |Π_P| = 1 [proved by hand; computed]
Write Π = {p} and K = S_p ⊔ C_p ⊔ {r_p}. Then S = Σ_w a'_w c_w, where
c_w = 1 + Σ_{excursions p→…→p with x-label w} ρ. The excursions are p→α_j→p, p→β_l→p and
p→α_j→β_l→p, and ρ is a ratio of β's.
- **Lemma K2.** For an excursion p→α_j→p with x'-label u ∈ S_p and x-label v ∈ C_p,
  T_j ⊆ {u, v, r_p}. So ρ = β_{Q(u)}/β_{T_j} equals 1 unless T_j = {v, r_p}, i.e. v = r̄_p. The
  same holds for β-excursions. *Proof.* T_j ∩ S_p ⊆ B'_j ∩ S_p = {u} and T_j ∩ C_p ⊆ A'_j ∩ C_p = {v}. ∎
  Consequence: for w ∉ {r_p, r̄_p}, every single-item excursion with x-label w has ρ = 1, so it
  contributes exactly 1, which cancels σ's 1 in characteristic 2. This "1 + 1" cancellation is the
  whole mechanism of every failure seen.
- **Lemma K3.** If Π_P = {p} and no α→β arc is labelled {x, r_p}, then D′(x) holds, so m ≤ f.
  *Proof.* x-labels of α-excursions lie in C_p and those of β-excursions in S_p, so c_{r_p} = 1. ∎
  (Equivalently: D_0(x, r_p) has no a-arcs into or out of p.)
- **Anatomy of the failures** (`pi1anat.py`). The only |Π| = 1 failures in the data are two
  (4,5) sub-families. In each, the 6 points of K are hit by exactly 6 x-excursions (2 β, 1 α, 3
  α→β), one per point, and every one has ρ = 1, so S ≡ 0. The partner orientation x' sees the same
  α/β excursions with the label roles swapped, plus one β→α excursion, and its counts are
  (2,0,1,0,1,0) — not all odd — so D′(x') holds.
- **Computed:** for |Π_P| = 1, obtained by deleting all but one Π item from stored families,
  **at least one orientation of P works in 15 203 / 15 203 cases** (10 147 from `sat`, 5 056 from
  `new_sat`). One orientation fails in 3 of them. **Conjecture K (|Π| = 1): D′(x) or D′(x') holds.**
  Lemma K3 is the proved part. **Round 2: Conjecture K is false at (5,8), (6,7) and true at
  (4,5), (5,6), (4,7) — see §2.4.**

### 2.3 Other routes tested [computed]
- Π-excursion digraph acyclic (so S is triangular): only 105 / 2 734 orientations in 300 saturated
  families. The SCCs are large (up to 15 in `sat`, 28 in the 69-families). Not a proof route.
- Random even subgraphs E over GF(2) (pure GF(2) Lemma N): success rate per E is 9% (small) and
  1.4% (69-families); 20 of the 40 large families had no success in 100 samples. Not a practical
  certificate.

### 2.4 Conjecture K: exact search (round 2)

`conjK.py`. Fix P = {0,1}, x = 0, Π = {p} with p over orbit representatives of the stabiliser of
(P, x) in Aut(PM) (3, 4, 3, 4, 5 orbits at (4,5), (5,6), (4,7), (5,8), (6,7)). o-items never enter
M_0(P) and deleting items keeps strong validity, so a counterexample may be taken to be {p} ∪ (α, β
items). Since S^x = Σ_w a′_w c_w with c_w = 1 + Σ_e μ_e, μ_e a Laurent monomial in β (Lemma K2's
ratios; α→β excursions give β_{Q(u)}β_{Q(v)}/(β_{T_j}β_{T_l})), **generic failure of x ⇔ for every
label w and monomial μ, #(excursions with x-label w and monomial μ) ≡ [μ = 1] (mod 2)**. This is an
exact XOR system over item literals and products of two item literals. Both orientations are
imposed. Encodings: CP-SAT (AddBoolXOr) and CNF (Tseitin XOR chains) solved by CaDiCaL 1.5.3.

| (a,b) | orbits | both orientations fail (generic) | β ≡ 1 version | solvers |
|---|---|---|---|---|
| (4,5) | 3 | INFEASIBLE ×3 | INFEASIBLE ×3 | CP-SAT, CaDiCaL agree |
| (5,6) | 4 | **INFEASIBLE ×4** | FEASIBLE in 1 orbit (11-item config) | CP-SAT, CaDiCaL agree |
| (4,7) | 3 | INFEASIBLE ×3 | — | agree |
| (5,8) | 4 | **FEASIBLE in 1 orbit** (16 items) | — | agree |
| (6,7) | 5 | **FEASIBLE in 4 orbits** (12–20 items) | — | agree |

Checks: sanity mode "only x fails" is FEASIBLE where expected and every solution is confirmed by
the referee-4 `M0`/`det` (generic det M_0(x) = 0 at 4 random GF(2^16) points, det M_0(x') too in the
both-fail solutions, literal validity) — `conjKcheck.py`. Restricting the XOR system to labels
w ∈ {r_p, r̄_p} (the coordinator's suggested first route) is FEASIBLE at (5,6): both r_p-coefficients
can vanish at once (17 / 10 147 stored cases at β = 1), so a proof must use all labels
(`keep=` option: no proper class subset of {r, r̄, S_p, C_p} suffices at (5,6)).

**Lemma K1′ ((5,6) only)** [proved from Conjecture K at (5,6), computed exact]. For a strong-valid
(5,6) PM family and a T-pair P with t_P ≥ 1: m ≤ 74 + t_P. *Proof.* Keep one p ∈ Π_P and delete
the other t_P − 1 items of Π_P: F′ is strong-valid with |Π_P| = 1, so some orientation of P has
det M_0 ≢ 0 (Conjecture K at (5,6)), and Theorem D′ gives |F′| = m − t_P + 1 ≤ 75. ∎
(With "D′ for |Π_P| ≤ k" one would get m ≤ f − k + t_P; closing (5,6) this way needs k ≥ 15.)

**Extension test** (`extendK.py`): the (5,8) configuration, extended by o_P items to all-T strong-valid
families (CP-SAT, random weights): m = 117, 114, saturated, D′ fails exactly at x ∈ P, holds at the
other 10 orientations, generic Lemma N holds. Choosing P by largest t_P or by most split positions
does not avoid failures either: among the 116 GF(2)-failing orientations of §3, 25 sit at a T-pair
of maximal t_P and 14 at maximal split count.

### 2.5 Round 3 details

| search | (a,b) | result |
|---|---|---|
| two pairs, |Π| = 1 each, all 4 orientations fail (`conjK2.py`) | (5,8) | 22/22 orbits INFEASIBLE (CP-SAT, CaDiCaL) |
| same | (6,7) | **FEASIBLE: 24 / 446 orbits** (CP-SAT and CaDiCaL agree on every orbit) |
| same + any number of extra Π_{P1} items with no arcs into them from α/β of P1 (P1 fails via zero row) | (5,8) | 22/22 orbits INFEASIBLE (CP-SAT, CaDiCaL) |
| add second Π item q to a K-failing configuration (`addq.py`) | (5,8), (6,7) | failure kept for 474/705 … 789/1144 q |
| greedy growth of Π_{P0} keeping failure (`growPi.py`) | (5,8) | t_{P0} = 38 reached |
| saturate by α/β items keeping failure (`growKeep.py`) | (5,8) | saturated, m = 79, t and split both maximal at P0 |
| extend a two-pair (6,7) solution by items o for both pairs (`extend2.py`) | (6,7) | saturated, m = 128, D′ fails at 4/12 orientations |
| third failing pair, |Π| = 1 (`conjKk.py`), all 24 (p1,p2) orbits × all K-failing p3 | (6,7) | 27 084 / 27 084 INFEASIBLE (CP-SAT); CaDiCaL re-check of 4 starts (0, 5, 12, 20): 4 539 / 4 539 INFEASIBLE, agrees |

Construction of the m = 79 example: K-failing configuration (conjK, (5,8), orbit 2) → add Π items
greedily (t = 38) → add o_{P0} items (`extendK.py`, m = 60, 5 free pairs) → add α/β items of P0 while
the failure persists (m = 79, 0 free pairs). `logs/growKeep_5_8_ab_s1.json`.

## 3. The GF(2) sharpening D′₂ [computed exact]

Specialise β ≡ 1 and a' = 1_Z (Z ⊆ K). Then M_0(x) becomes a 0/1 matrix over GF(2): α/β loops;
Π loops iff |Z| is odd; x'-arcs Π→α and β→Π always; x-arcs Π→β, α→Π, α→β iff their label point
lies in Z. Its determinant is the parity of the number of cycle covers of this digraph D(x,Z).
- **D′₂(x): some Z ⊆ K gives an odd number of cycle covers.** D′₂(x) ⇒ D′(x) ⇒ m ≤ f.
- **Census of all 26 915 stored saturated families** (`gf2census.py`, `logs/gf2census_*.jsonl`):

  | set | families | D′₂ for some x | D′₂ for every x | failing orientations |
  |---|---|---|---|---|
  | `sat` (4,5)…(6,7) | 8 018 | **8 018** | 8 005 | 14 / 86 852 |
  | `new_sat` (5,6)…(7,8), m ≤ 276 | 18 897 | **18 897** | 18 806 | 102 / 212 908 |

  Generic D′ holds for every x in all of these (I's census). So the GF(2) specialisation loses
  116 orientations, but never all orientations of a family.
- Generic-β D′ against β ≡ 1 on 150 + 4 families: identical (150/150, 4/4).
- **Conjecture D′₂** (sharpest form): every Hole-1 family has an orientation x and Z ⊆ X∖P with
  an odd number of cycle covers of D(x,Z). This is a purely combinatorial parity statement.
- Variant FP₂ (both orientations at once). h = 1 on {x,u} for u ∈ Z and on {x',u} for u ∉ Z, on
  every PM edge in K, and h(P) = |Z| mod 2. This is an even subgraph. It works for some P in 160/160
  families and for 663/667 of the P's.

## 4. New data for the conjecture
- 40 large (5,6) Hole-1 families with m = 53–69 (`data/big_5_6.jsonl`, CP-SAT with random
  weights). These are much larger than all earlier saturated (5,6) data (m ≤ 44). For every one
  checked (12), every orientation satisfies D′ and D′₂, and generic Lemma N holds.
- D-resistant (5,6) families with m = 39, 50 (`data/dres_5_6.jsonl`): D′ holds for every x.

## 5. Status of the runs and what would settle (5,6)
- Stopped, with no answer: CP-SAT allT max (bound 79, incumbent 69); HiGHS MIP (root bound 80.0,
  ~900 nodes); plain feasibility m ≥ 76 with the R/K1/Bollobás cuts (3 workers, ~75 min); the two
  certificate-resistance runs of §1.3.
- No UNSAT or optimality claim is made for (5,6), so no second-solver or DRAT check applies.
  The (4,5) values were double-checked: CP-SAT and HiGHS agree on 17.
- *What is missing.* The bound is algebraic: Theorem R is tight on whole r-classes, and the allT
  optimum is a restricted family plus one item. Pure LP/CDCL search sees only the counting bounds,
  which are 90 or more. A proof at (5,6) needs D′ (or D′₂) for the resistant families, or a solver
  given algebraic certificates as constraints. §1.3 is a first version of that; the certificates
  encodable so far (D, μ) do not make the m ≥ 76 instance easy.

### Round 2 runs (completed in round 3: final bounds 82 and 83 after 4 h, incumbent 69)
- `cpsym.py 5 6 ... k1=1 vc=0` (K1′ cut m − t_P ≤ 74, Bollobás, Theorem R, lex-leader t_0 ≥ … ≥ t_4 and
  r(2k) ≥ r(2k+1) under Aut(PM)): bound 82 after 1 min. `cpsym.py ... k1=1 vc=0 sym=0`: bound 89.
  Adding the 160 static Theorem-D vertex-cover cuts made CP-SAT slower (bound 90). Both runs write
  `logs/cpsym_5_6_<tag>.json` at the end; an UNSAT/≤ 75 claim would need a second solver.
- Observation: every manual cut/symmetry constraint so far *weakens* CP-SAT's own bound (79 without
  them); the obstacle is algebraic (Theorem R tightness), not search.

## Files (`compute/calbet/k/`)
- Round 5: `pencil.py` (N_w, kernels, compression search), `walks.py` (|Π| = 1 walk systems),
  `conjKkx.py pairs=… diag=1` (diagonal-only relaxation), `data/multipi_failures.jsonl`,
  `data/conjK_failing_configs.jsonl`.
- Round 4: `schurdiag.py` (Schur-complement anatomy of failures), `conjKkx.py` (three pairs, extra Π items,
  numpy-precomputed conflicts; CP-SAT or `solver=sat`), `addq1.py`, `dpp.py`, `dpp_trunc.py` (D″),
  `data/I_nonsat_failures.jsonl`, `data/twopair_core_6_7.jsonl`.
- Round 3: `conjK2.py` (two pairs; `extra0`, `pick`, `stop`), `conjKk.py` (depth search, CP-SAT or
  `solver=sat`), `k2check.py`, `extend2.py`, `growPi.py`, `growKeep.py`, `addq.py`, `advD.py`,
  `kern.py`, `famstats.py`, `pi2test.py`. Data: `data/dprime_fail_two_pairs_6_7.jsonl`,
  `data/dprime_fail_maxT_maxsplit_5_8.jsonl` (+ `.json`).
- Round 2: `conjK.py` (exact Conjecture-K search, CP-SAT / CaDiCaL, `beta=gen|1`, `only=`, `keep=`),
  `conjKcheck.py` (independent referee-4 check), `extendK.py` (o_P extension + full D′ test),
  `pi1rp.py`, `pi1rel.py`, `pi1look.py` (|Π| = 1 parity anatomy), `cpsym.py` ((5,6) bound with K1′ and
  symmetry breaking). Data: `data/conjK_beta1_cex_5_6.jsonl`, `data/dprime_fail_both_orient_5_8.jsonl`.
- `pmlib.py` (model, literal validity), `cuts.py` (class and Theorem-U cuts), `d0cuts.py`
  (Theorem-D vertex-cover cuts).
- `cpmax.py`, `cpmax2.py`, `mipmax.py`, `lpbound.py`, `lp2.py`, `lp3.py`, `sepLP.py`: optimisation and
  LP bounds.
- `classmax.py`, `zmax.py`, `rclass.py`: class maxima.
- `feas76.py`, `feasD0.py`: feasibility, with certificate-resistance.
- `genbig.py`: large Hole-1 families. `dtest.py`, `spec_test.py`, `checkD0.py`: D′, β = 1 and Theorem-D
  checks, using the referee-4 implementation.
- `gf2m0.py`, `gf2test.py`, `gf2types.py`, `gf2census.py`, `fp2.py`, `gf2lemmaN.py`: GF(2) forms.
- `excur.py`, `pi1test.py`, `pi1both.py`, `pi1anat.py`, `showfail.py`: Π-structure and the |Π| = 1
  case.
- `logs/`: JSON results (no paths).
