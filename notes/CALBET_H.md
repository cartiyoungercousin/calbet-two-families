# Calbet two-families conjecture: the cores outside "|X| = n+1, U = X" (agent H)

Notation as in CALBET.md and CALBET_C–F.md: n = a+b−2, T_i = A_i∩B_i, S_i = A_i\T_i,
C_i = B_i\T_i, Y_i = A_i∪B_i, R_i = X\Y_i, 𝒯 = {T_k}, U = ∪𝒯, ↓𝒯 = {∅} ∪ {{u} : u ∈ U} ∪ 𝒯,
excess e = |X| − n. Validity: A_i∩B_j ∉ ↓𝒯 for i ≠ j. "Core" is F's definition (CALBET_F §2) with
referee round 2's wording fix (leaf tests re-applied after merging). An *excess core* is a core with
e ≥ 2. (A core with e = 1 has U = X by Corollary O1, so "excess core" covers everything outside the
|X| = n+1, U = X case, which this note does not touch.) Code and logs: `compute/calbet/h/`.

## Outcome: **PROVED for a class** (stated exactly in §6), otherwise **OPEN**; no counterexample

1. **The excess cores are not small** [proved by hand + computed] (§1).
   - **Lemma M (monotonicity).** On a fixed ground set, every valid superfamily of a merge-free core
     is again a core.
   - So F's observation "the excess cores have m ≤ 30" is an artefact of where they came from.
     The adversarial generator (perturbed tight example → core → growth) gives excess-2 cores
     with **m = 42 at (5,5)** (f = 48) and **m = 68 at (5,6)** (f = 75) (§5).
   - Consequence: no argument of the form "irreducible + excess ≥ 2 ⇒ m small" can work. A bound
     for excess cores is a bound for every valid family on X that contains a core.
2. **Lemma MD_k (multi-part decomposition)** [proved by hand] (§2). A new bound-level reduction
   that strictly generalises Lemma SD (SD is k = 1). For k = 2, the family is split into four parts
   of types (a, b−2), (a−1, b−1), (a−1, b−1) and (a−2, b), and each part only has to be valid *on
   its own*.
   - It reduces 169 of the 171 stored excess cores, all of which are SD-irreducible.
   - It reduces **none** of the 38 generated near-extremal cores it was run on.
3. **Theorem P6** (coordinator's split-T-pair reduction) is **verified** (§3). It fires on 2 of the
   171 stored excess cores and on 13 of the 44 generated ones.
4. **Theorem H1** [proved by hand from Theorem O] (§4). It generalises Corollary O1 to every excess
   e: an n-set K ⊇ U plus a linear order on X\K in which, for every item, the outside B-points
   precede the outside A-points.
5. **Coverage** [computed; every step is a proved reduction or a referee-verified certificate] (§5).
   - **Stored excess cores: all 171 close.** 169 close by a Theorem O′ leaf (whole family; det
     level, referee-verified), and 2 by one MD_2 step followed by closure of the parts.
   - **Generated cores: 71 of 74 close** (69 by O′, 2 by P6).
   - **The 3 exceptions (`data/survivors.jsonl`)** are all of one shape: (5,5), m = 36–38, e = 2,
     |U| = n = 8, 𝒯 a perfect matching of U, and two non-U outside points.
     - They are irreducible under merge, split, SD, XS, MD_2 and P6.
     - Theorems O and O′ fail on all three; O3 was tried on the first and also fails. The reason is
       a 2-cycle in D_U between an (S,C)-item and a (C,S)-item.
     - They are still certified by **Proposition E** (d = 8, end-to-end check).
   - Proposition E certifies **every** excess core tested: 171 stored + 74 generated.
6. **No family fails everything.** No counterexample was found, including in the adversarial search.

---

## 1. Monotonicity: excess cores form an up-set

**Lemma M** [proved by hand]. Let C ⊆ F be valid families of type (a,b), 5 ≤ a ≤ b, on the same
ground set X (X_C = X_F). Suppose C is a core in which no merge is possible. Then F is a core in
which no merge is possible.

*Proof.* Write U_C ⊆ U_F for the two T-unions; then ↓𝒯_C ⊆ ↓𝒯_F. Each condition is checked in
turn.

- *Not restricted.* |X| > n for both.
- *Not O1.* If |X| = n+1, then U_C = X because C is not O1, so U_F = X.
- *Not Theorem U.* Some i ∈ C has U_C ⊄ Y_i, hence U_F ⊄ Y_i.
- *No merge.* Let x, y ∈ X\U_F ⊆ X\U_C. In C, x and y lie in a common Y_i (C is merge-free), and
  that Y_i is also in F. This uses X_C = X_F.
- *No splitter.* A splitter of F is a point x ∉ U_F with x ∈ Y_i for all i ∈ F. Then x ∉ U_C and
  x ∈ Y_i for all i ∈ C, so x would be a splitter of C.
- *No shrinking decomposition.* Suppose (I₁, I₂, s_i, c_i) is an SD of F. Restrict it to C. Each
  restricted part is a subfamily of the corresponding part of F. A subfamily of a valid family is
  valid: the diagonals and cross intersections are unchanged, and its down-set is smaller. So C
  would have an SD.
- *No XS.* Suppose x ∉ U_F and every j ∈ I₀^F(x) has an admissible move, with R ⊆ X\(B_j ∪ {x}).
  Then x ∉ U_C and I₀^C(x) = I₀^F(x) ∩ C. The same moves are admissible in C: each checked
  intersection avoids ↓𝒯_F ⊇ ↓𝒯_C. So C would have an XS move-set. ∎

- The proof also works for e = 1. It needs a merge-free core, and all of F's recorded cores are
  merge-free because the reducer merges maximally first.
- If F uses new points, merge-freeness can fail, and only that one condition. Every other
  condition goes through verbatim.

**Computation** (`extend.py`, `corecheck.py`).
- *Method.* Local search adds compatible items on the core's own ground set (candidates
  enumerated with numpy). When stuck, it drops a few non-core items and regrows.
- *Checks.* Every output is re-checked with the referee's literal validity test (all k) and F's
  top-level core test (merge, split, exact SD, XS, leaves). Every output was a core, as Lemma M
  predicts.
- *Results* (`logs/extend_all.jsonl`; 90 of the 171 cores grown before the job was stopped,
  40 s each):

| core type | grown | largest m (start m) | f |
|---|---|---|---|
| (5,5), e = 2 | 33 | **42** (30, `stress_near#305`) | 48 |
| (5,5), e = 3 | 3 | 17 (12) | 48 |
| (5,6), e = 2 | 48 | 27 (18) | 75 |

- The 42-core has |U| = 8 = n and 𝒯 a perfect matching of U. It consists of 40 items inside U
  plus 2 items through the two non-U points (one with them as S/C, one as C/S).

**Consequence for ideas (1)–(2) of the brief.** Irreducibility is an up-closed property on a fixed
ground set, so it cannot force m to be small. A counting proof for excess cores would have to
reach within 6 of f at (5,5) (and within 3 for splitter-free families, by F §5). This is not
excluded, but it is no easier than the general case.

## 2. Lemma MD_k: multi-part decompositions

Put φ(a,b) = f(min(a,b), max(a,b)) for a, b ≥ 2, and φ = 0 if a ≤ 1 or b ≤ 1.

**Pascal inequality** [proved by hand; computed for 2 ≤ a ≤ b ≤ 30 and every k, 12 180 cases,
0 violations, `mdbound.py`].

> φ(a,b) ≥ φ(a−1,b) + φ(a,b−1) for a, b ≥ 2. Hence Σ_{p=0}^{k} C(k,p) φ(a−p, b−k+p) ≤ φ(a,b).

*Proof.*
- *a = 2:* φ(2,b) = 1, φ(1,b) = 0 and φ(2,b−1) ≤ 1. The case b = 2 is symmetric.
- *3 ≤ a < b:* the identity f(a−1,b) + f(a,b−1) = f(a,b) (CALBET_F §1). The case a > b is
  symmetric.
- *a = b:* f(a,a) − 2f(a−1,a) = 2^{a−2} > 0 (CALBET_F §1).
- *Iteration:* induction on k, grouping ρ ∈ {0,1}^k by its first k−1 coordinates. ∎

**Lemma MD_k** [proved by hand]. Let 𝓕 be valid of type (a,b) and k ≥ 1. Suppose
I = ⊔_{ρ∈{0,1}^k} I_ρ and, for i ∈ I_ρ with p = |ρ|, there are sets D_i ⊆ S_i with |D_i| = p and
E_i ⊆ C_i with |E_i| = k−p, such that every part

> 𝓕_ρ = {(A_i \ D_i, B_i \ E_i) : i ∈ I_ρ}

is a valid family (with respect to its own down-set). Then m ≤ Σ_ρ φ(a−|ρ|, b−k+|ρ|) ≤ f(a,b),
assuming the conjecture for all types with a′+b′ = a+b−k.

*Proof.*
- *Types.* Deletions avoid T_i, so (A_i\D_i) ∩ (B_i\E_i) = T_i still has 2 points. A non-empty part
  has type (a−p, b−k+p) with both entries ≥ 2, since p ≤ |S_i| = a−2 and k−p ≤ b−2.
- *Count.* By the induction hypothesis (after transposing if a−p > b−k+p; validity is symmetric
  in A and B), |I_ρ| ≤ φ(a−p, b−k+p). Sum, and apply the Pascal inequality. ∎

**Remarks.**
- k = 1 is exactly Lemma SD.
- For k ≥ 2, MD_k is strictly weaker as a requirement than iterating SD k times: parts of the same
  type are never required to be valid *jointly*, and the (a−1,b−1) items may delete on both sides.
- For k = 2 and a = b the bound is strict: 40 < 48 at (5,5), 150 < 166 at (6,6). For b ≥ a+2 it
  is exact (110 = 110 at (5,7)).

**Computation** (`md.py`). Exact SAT (CaDiCaL), with option variables (class, deleted points) per
item and clauses for every same-class pair (i,j) whose W = (A_i\D_i)∩(B_j\E_j) is ∅, a singleton
of the class's own U, or a T-pair of the class.
- Every solution is re-checked with the referee's literal validity test per part.
- MD_1 finds nothing on any core, which agrees with F's SD-irreducibility.
- MD_2 reduces **169/171** stored excess cores, and 5 of the 6 grown test cores. The 42-core is
  MD_2-irreducible (UNSAT in 37 s).
- On the generated near-extremal cores (§5), MD_2 reduces **0 of the 38** tested (m ≤ 60). So
  MD_2 removes the np1-derived excess cores, but not the near-extremal ones.

## 3. Theorem P6 (coordinator's split-T-pair reduction): VERIFIED

*Statement.* Let P = {p,q} ∈ 𝒯, and suppose every i has T_i = P, or p ∈ S_i and q ∈ C_i, or
q ∈ S_i and p ∈ C_i. Then m ≤ C(n−2,a−2) + 2f(a−1,b−1) = f(a,b), assuming the conjecture at
a+b−2.

*Check of the proof* [re-derived by hand].
- **The class I_P = {i : T_i = P}.** For i ≠ j in I_P:
  - A_i∩B_j = P ∪ (S_i∩C_j), because S_i ∩ P = C_j ∩ P = ∅.
  - If S_i∩C_j = ∅, then A_i∩B_j = P ∈ 𝒯, which is invalid. Also S_i∩C_i = ∅.
  - So (S_i, C_i)_{I_P} is a Bollobás system of type (a−2, b−2), and |I_P| ≤ C(n−2, a−2).
- **The class I_pq** (p ∈ S_i, q ∈ C_i). Replace item i by (A_i−p, B_i−q).
  - T_i ∩ P = ∅, so T_i is kept and the type is (a−1, b−1).
  - For i ≠ j in I_pq: p ∉ B_j (because p ∈ S_j) and q ∉ A_i (because q ∈ C_i). So
    (A_i−p)∩(B_j−q) = A_i∩B_j, and the class's down-set lies inside ↓𝒯. The class is valid.
- **The class I_qp** is symmetric.
- **The sum** is exact by (I1). ∎

- The proof uses only the classical Bollobás theorem and the induction hypothesis.
- It is a decomposition in the sense of §2, with one part bounded by Bollobás instead of
  by induction.

**Firing rate** (`p6.py`, which also re-checks the Bollobás property and both deleted classes on
every firing family):
- stored excess cores: **2/171**, namely `greedy_a5_b5_N10_s22_e30#1/core0` (U = X, m = 29) and
  `stress_near#305/core0` (m = 30), both with P = {0,1};
- grown cores: 1/90 (the 42-core), plus the one test copy of it;
- generated cores (round 1): **13/44**, all derived from the tight example, whose first T-pair
  {0,1} survives as a split pair.

P6 needs P ⊆ Y_i for every i. This holds only in families that keep the tight example's top-level
structure, and is rare otherwise.

## 4. Theorem H1: an outside-order form of Theorem O (generalises Corollary O1)

**Theorem H1** [proved by hand from Theorem O, which the referee verified]. Let 𝓕 be valid, and let
K ⊇ U be an n-set. Suppose X\K has a linear order < such that, for every item j, every point of
C_j\K precedes every point of S_j\K. Then det M ≢ 0, so m ≤ f.

*Proof.*
1. Suppose D_K has a cycle i_1 → i_2 → … → i_L → i_1 (L ≥ 2).
2. Each arc carries a point y_t ∈ (A_{i_t} ∩ B_{i_{t+1}}) \ K.
3. y_t ∉ K ⊇ U, so y_t lies in no T. Hence y_t ∈ S_{i_t} and y_t ∈ C_{i_{t+1}}.
4. At the vertex i_{t+1}: y_t ∈ C_{i_{t+1}}\K and y_{t+1} ∈ S_{i_{t+1}}\K, so y_t < y_{t+1}.
5. Going around the cycle gives y_1 < y_2 < … < y_1, a contradiction.
6. So D_K is acyclic, and Theorem O applies. ∎

- **Corollary O1 is the case e = 1.** There |X\K| = 1, and no item has its outside point on both
  sides, so the order condition is vacuous.
- More generally, the only items that can lie on a cycle of D_K are those with outside points on
  both sides (J_K). Theorem O needs acyclicity only on J_K.

**Coverage** (`h1.py`). H1 needs |U| ≤ n, which leaves only the 19 excess cores with
|X\U| ≥ e. Of these, H1 covers 1, and plain Theorem O (K ⊇ U, acyclic) covers 4 more. The rest are
covered by Theorem O′ with K ⊉ U (§5). So H1 is a clean proved class, but a thin one.

## 5. Coverage of the excess cores [computed]

`battery.py`: Theorem O/O′ (whole family or SCC blocks, C's `thmO.block_ok2`), E's Proposition E
solver (20–30 s, end-to-end verified) and MD_2. `reduce2.py`: F's reducer plus an O′ leaf, P6 and
MD_2, recursively. (|X| = n+1, U = X nodes would be handed off; none occurred.)

| set | # | O/O′ (whole) | Prop E | MD_2 reducible | closed by `reduce2` |
|---|---|---|---|---|---|
| stored excess cores (F) | 171 | 169 | 171 | 169 | **171** (169 by an O′ leaf, 2 by MD_2 then closure) |
| grown cores (test run) | 6 | 6 | 6 | 5 | 6 |
| generated, round 1 (`data/gen_cores_run1.jsonl`) | 44 | 42 | 44 | 0/38 | 43 (42 O′, 1 P6) |
| generated, round 2 (`data/gen_cores_run2.jsonl`) | 30 | 27 | 30 | 1/26 | 28 (27 O′, 1 P6) |

(Prop E uses a 20–30 s budget with end-to-end verification. MD_2 was tested only on m ≤ 60. P6
fires on 3 of the 30 round-2 cores.)

- By type, the stored set has: U = X, e = 2 (118: 117 O′); 1 non-U point (33); 2 non-U points
  (18); 3 non-U points (2, e = 3); all with a = 5.
- *Which K works.* There is no uniform rule. In 138 of the 169 O′-covered cores, some working K
  has X\K = R_i for an item i. In the other 31, no working K has this form (`okstruct.py`).

**The generator** (`gen_core.py`). It takes the tight example on [n] minus r ∈ {2,…,30} items,
regrows it greedily on N = n+2 points, keeps the result if it is a top-level core, and then grows
it for 20 s on its ground set (Lemma M).
- *Round 1:* 900 s; one worker's output per type survived a logging bug.
  - (5,5,10): 38 cores, m = 30–42 (start 19–24).
  - (5,6,11): 6 cores, m = 61–68 (start 47–49).
- *Round 2:* 600 s, same bug.
  - (5,5,10): 26 cores, m = 27–42.
  - (5,6,11): 4 cores, m = 66–68.
- *Checks.* Every output was re-checked with the literal validity test and the core test. The bug
  is fixed in the current `gen_core.py`.
- *Largest excess-2 cores found:* **42 at (5,5)** (f = 48) and **68 at (5,6)** (f = 75).

**The survivors** (`data/survivors.jsonl`).
- `s300_11` and `s300_15` (m = 36) have the same shape as `s102_12`: 32 items inside U, plus
  (S,C)/(C,S) items forming a 2-cycle of D_U (in `s300_15`, several cycles through 4 split items).

The first survivor in detail: `gen_5_5_10_s102_12`.
- *Data.* (5,5), m = 38, X = 10 points, U = {0,…,7}, 𝒯 = {01, 23, 45, 67}. 34 items lie inside U;
  the other four use the non-U points 8 and 9, with patterns (S,−), (S,C), (C,S), (C,−).
- *Why Theorem O fails.* D_U has the arcs 18→21 (via 8), 19→20 (via 8) and 20→19 (via 9). The
  2-cycle 19 ↔ 20 runs between the two split items. This is exactly the configuration that H1
  excludes.
- *Other certificates.* O′ fails for every n-set K. O3 finds no weights (20 random tries per K).
  The support digraph is strongly connected (one 38-item SCC). P6 and MD_2 do not apply.
- *Proposition E* certifies it (d = 8, end-to-end meet-matrix check).
- So **any proof of the excess case must reach beyond Theorems O/O′/O3 plus the reductions.**
  Proposition E-type orders with non-trivial φ are needed.

## 6. What is proved, exactly

**PROVED (class).** The bound m ≤ f(a,b) holds for every valid family 𝓕 (any excess) satisfying
any one of the following, assuming the conjecture for smaller a+b where indicated (†):

- (H1) an n-set K ⊇ U and a linear order on X\K with C_j\K < S_j\K for every j;
- (MD_k)† an MD_k decomposition for some k ≥ 1 (contains Lemma SD);
- (P6)† a split T-pair (coordinator's theorem, verified here).

Together with F's reductions, the reduction theorem becomes: *the conjecture follows from the bound
for cores that are also MD_2- and P6-irreducible and not O′-certified.* Among the excess cores
tested, three such families remain, all of one shape (§5). Proposition E certifies them, but no
proved general class covers them.

**OPEN.**
1. **Excess cores in general.** By Lemma M, this is not a "small" class: it contains every valid
   family on X that contains a core.
   - The obvious sharp form, "every MD_2/P6-irreducible excess core is O′-certified", is
     **false**: the 3 survivors of §5 refute it.
   - The sharpest statement consistent with all data is that every excess core has a Proposition E
     certificate (171 stored + 74 generated, all certified).
   - **Sharpest concrete open subcase:** |U| = n, 𝒯 a perfect matching of U, X\U = {x, y}, and D_U
     containing a cycle of (S,C)- and (C,S)-items.
2. **Near-extremal excess cores.** These are an extremal-type block inside an n-set K ⊇ U, plus a
   few items through the e non-U outside points.
   - D_K has arcs only between items that use outside points. Cycles need items with outside
     points on both sides (§4).
   - H1 proves the case without such cycles.
   - The open case is a 2-cycle between an (S,C)-item and a (C,S)-item with small cross
     intersections, as in the survivor. Proposition E handles it with d = 8, by an order and a
     non-coordinate φ. A uniform construction for "an n-set block plus a cycle through the outside
     points" is the natural next target.

## Files (`compute/calbet/h/`)

- `extract.py`: pulls the 171 excess cores from F's reduce logs (`data/cores_excess.jsonl`).
- `stats.py`, `analyse.py`, `okstruct.py`: core statistics, ν(𝒯) and U*-type tests, and which K
  work for O′.
- `corecheck.py`: F's top-level core test plus literal validity.
- `extend.py`: core growth (Lemma M); logs `extend_test.jsonl`, `extend_all.jsonl`.
- `gen_core.py`: perturbed tight example → core test → growth.
  - Raw logs: `gencore_*.jsonl`, `gencore2_*.jsonl`.
  - Flattened: `data/gen_cores_run{1,2}.jsonl`; survivors: `data/survivors.jsonl`.
- `reduce2` logs: `reduce2_cores171`, `reduce2_gen1`, `reduce2_gen2`; `battery_gen{1,2}`.
- `md.py`: Lemma MD_k SAT (k = 1, 2) with a literal re-check; `mdbound.py`: the counting
  inequality.
- `p6.py`: P6 detection plus re-check of its proof steps.
- `h1.py`: Theorem H1 and Theorem O (K ⊇ U).
- `battery.py`: O/O′/SCC, Proposition E, MD_2; logs `battery_*.jsonl`.
- `reduce2.py`: the extended reducer; logs `reduce2_*.jsonl`.
