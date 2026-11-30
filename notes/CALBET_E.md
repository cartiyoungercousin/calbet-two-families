# Calbet two-families conjecture: Question 10 (agent E)

Notation as in CALBET.md, CALBET_C.md and CALBET_D.md: n = a+b−2, T_i = A_i∩B_i,
S_i = A_i\T_i, C_i = B_i\T_i, Y_i = A_i∪B_i, 𝒯 = {T_k}, U = ∪𝒯, ↓𝒯 = {∅} ∪ {{u} : u ∈ U} ∪ 𝒯.
Validity: A_i∩B_j ∉ ↓𝒯 for i ≠ j. An arc (i,j) is a pair i ≠ j with |A_i∩B_j| ≤ 2, and its label
is W_ij = A_i∩B_j. Lemma R (CALBET.md) gives rank(ι_F : Λ^aV → Λ^{a−2}V) ≤ g(n,a−2) = f(a,b)
for every 2-form F on V = F^n, char F = 2. Code and logs are in `compute/calbet/e/`. Every
random test is over GF(2^16).

## Outcome: **OPEN (sharpest statement + obstruction)**, with several new proved classes

Question 10 is **not proved**, and no family fails it. What is new:

1. **Proposition E** [proved by hand]. A strictly stronger form of Proposition 4:
   - the spanning condition (b) is relaxed to (b♯);
   - each backward arc may be charged to A_i or to B_j;
   - the test sets are free.

   It is checked end to end, and the B-side form is verified separately (§1).
2. **The A-system reduction** [proved by hand]. The conjecture needs only the A-sides together
   with property (P1).
   - **Theorem A_n**: if |∪_i A_i| ≤ n, the bound holds.
   - **Ghost Lemma**: a point outside U splits the problem into an (a−1)-problem and an a-problem
     in dimension n−1, and this split is tight for f.
   - Recursing on the Ghost Lemma, with Theorem A_n and the coordinate fold as leaves, gives a
     family of certificates that are **proofs** (§2). They certify:
     - 212/256 stored families;
     - 3 190/3 200 "hard" families;
     - 346/349 new stress and near-extremal families.
3. **Lemma N reduces to splitter-free families** [proved by hand]. Suppose x ∉ U lies in every
   Y_i. Then det M factorises as det M(𝓕₁)·det M(𝓕₂), where 𝓕₁ is of type (a−1,b), 𝓕₂ is of
   type (a,b−1), and both are valid (§3). The factorisation was checked numerically 75/75.
4. **The perfect-matching case reduces to a matching statement** [proved by hand]. Suppose 𝒯 is a
   perfect matching of an (n+1)-point ground set, and some perfect matching μ that is disjoint
   from 𝒯 has acyclic μ-labelled arcs. Then the balanced Tutte matrix of 𝒯 ∪ μ is an explicit
   Proposition-4 certificate (§4).
   - Such a μ exists for 21 031 of the 21 032 perfect-matching families [computed].
   - The single exception is **the disjoint form of agent D's conjecture failing**. It is still
     certified, by the Pfaffian construction and by the Proposition E solver.
5. **Obstructions to uniform rules.**
   - "All non-U points are ghosts" is **refuted** [proved by hand on computed families]. Valid
     stress families with Y₀∩U = T₀ and m > C(n−2,a−2) exist: 11 > 10 at (4,5) and 16 > 15 at
     (4,6). Their certificates need live non-U points.
   - **No fixed order rule is universal** [computed].
   - (P1) alone does **not** imply c-independence. There are P1 A-systems with m > g [computed].
     So any complete proof must use the B's at the leaves of the reduction.
6. **Every family tested is certified** [computed]:
   - 349 new stress/near-extremal families;
   - the 74 perfect-matching and N1-counterexample samples;
   - 21 032 perfect-matching families via §4 (21 031 by a good disjoint μ, 1 otherwise).

   This is in addition to agent D's 4 518. **No robust failure was found**, so there is no
   "FAILURE FOUND" item.

---

## 1. Proposition E: the relaxed triangular criterion

**Proposition E** [proved by hand]. Let (A_i,B_i)_{i∈I} be valid and V = F^n, with F infinite of
characteristic 2. Suppose there are a map φ : X → V, an alternating form F on V, a linear order
≺ on I, and for each j ∈ I a set Z_j ⊇ T_j with Z_j ∩ A_j = T_j, such that:

- **(E1)** F(φp, φq) ≠ 0 for every T-pair {p,q};
- **(E2)** φ(S_j) is linearly independent modulo span φ(Z_j), for every j;
- **(E3)** for every j ≺ i with |A_i∩Z_j| ≤ 2: F(φQ) = 0 for every pair Q with
  A_i∩Z_j ⊆ Q ⊆ A_i.

Then |I| ≤ f(a,b).

*Proof.*
1. *Test spaces.* By (E2), span φ(S_j) ⊕ span φ(Z_j) is direct, of dimension
   (a−2) + rank φ(Z_j) ≤ n. Extend it to V by a complement E_j. Put L_j = span φ(Z_j) ⊕ E_j. Then
   dim L_j = n−(a−2) = b and L_j ⊕ span φ(S_j) = V. Let λ_j ∈ Λ^bV be the wedge of a basis of L_j.
2. *The vectors c_i.* Put c_i := ι_F φ(A_i) = Σ_{Q⊆A_i,|Q|=2} F(φQ) φ(A_i\Q) ∈ Λ^{a−2}V. In
   characteristic 2 there are no signs.
3. *The matrix.* Let P_ij := c_i ∧ λ_j ∈ Λ^nV ≅ F. A term Q with (A_i\Q) ∩ Z_j ∋ x vanishes,
   because φ(x) ∈ L_j. So only terms with Q ⊇ A_i∩Z_j survive. There are none when
   |A_i∩Z_j| ≥ 3, and for j ≺ i they all vanish by (E3).
4. *Diagonal.* For i = j the only surviving term is Q = T_j, so
   P_jj = F(φT_j)·φ(S_j)∧λ_j ≠ 0, by (E1) and L_j ⊕ span φ(S_j) = V.
5. *Conclusion.* P is triangular with nonzero diagonal, so the c_i are linearly independent. They
   lie in Im ι_F, so |I| ≤ rank ι_F ≤ g(n,a−2) = f (Lemma R and (I2)). ∎

**Proposition 4 is the case Z_j = B_j and φ = (φ̄, ρ) with ρ generic.** A direct rank count gives
the following.

- For generic ρ, rank φ(Z) = min(|Z|, rank φ̄(Z) + n − d).
- So (E2) is equivalent to **(b♯): for each j, either φ̄(Y_j) spans W, or φ̄(S_j) is linearly
  independent modulo span φ̄(B_j).**
- The derivation: LHS = min(n, r̄_Y+n−d) and RHS = a−2+min(b, r̄_B+n−d). If r̄_B+n−d ≥ b,
  equality needs r̄_Y = d. Otherwise it needs r̄_Y = r̄_B+a−2. Each alternative implies the
  other's side condition.
- (b) is the first alternative only, so Proposition E contains Proposition 4. Theorem U♯ (§5)
  uses the second alternative essentially.

**B-side variant** [proved by hand; computed check]. Suppose Z_j = B_j and φ(B_j) is independent
(for instance when φ̄(Y_j) spans W). Then (E3) at the arc (i,j) may be replaced by:

> F(φR) = 0 for every pair R with A_i∩B_j ⊆ R ⊆ B_j.

- *Reason.* Here λ_j = φ(B_j) and P_ij = ⟨F, φA_i ∨ φB_j⟩. The meet has the second
  Grassmann–Cayley expansion Σ_{R⊆B_j} [φA_i, φ(B_j\R)]·R.
- *Derivation of the identity.* Laplace-expand along the two F-rows of the (n+2)×(n+2) matrix with
  rows (ξ(w), η(w), coordinates of w), where F = ξ∧η. The rows are dependent, so the full sum over
  all pairs vanishes. That gives A-side + B-side + mixed = 0, and the Grassmann–Cayley identity
  says A-side = B-side.
- *Checks.*
  - The two expansions agree on 300/300 random configurations, including configurations where A
    and B share 1 or 2 vectors (`bside_check.py`).
  - 78 certificates with every singleton constraint placed inside B_j pass the end-to-end check
    (inline test in this session, reproduced by `propE.py` with side "B").

So a backward singleton arc with label {y} needs only φ̄y ⊥ φ̄(A_i) **or** φ̄y ⊥ φ̄(B_j).

**Kernel form of (b)** [proved by hand]. Write G = φ̄ᵀωφ̄ for the Gram matrix. Then φ̄(Y_i) spans
W if and only if ker G projects onto F^{X\Y_i}.

- *Proof.* Im G ∩ F^{X\Y_i} = 0 ⇔ (ker G + F^{Y_i})^⊥ = 0 ⇔ ker G + F^{Y_i} = F^X.
- For |X| = n+1, this says: some kernel vector of G is nonzero at r_i, the point missing from
  Y_i. Ghosts are automatically in the kernel support.

**Remarks.**
- Free test sets: Z_j ≠ B_j need not satisfy any validity condition. Arcs with
  A_i∩Z_j ∈ ↓𝒯 that would put a T-pair among the Q's must then be forward.
- This contains agent D's Lemma X′ idea in the symplectic setting.
- Solver `propE.py`: the order heuristic, sides A/B/random, ghosts, every even d, (b♯), and an
  independent verifier `cverify` that rebuilds c_i and λ_j and checks P from scratch.

## 2. A-systems: (P1), Theorem A_n, the Ghost Lemma and the recursive certificate

Only the A_i enter c_i. An *A-system* is a list (A_i, T_i), T_i ⊆ A_i, |A_i| = a, together with
a dimension parameter N. It is *c-independent in dimension N* if the c_i = ι_Fφ(A_i) are
independent for generic φ : ∪A_i → F^N and generic F. Independence at one point gives
independence at the generic point, by Zariski openness. c-independence in dimension n implies
|I| ≤ g(n,a−2) = f.

**(P1)** [proved by hand]. For a valid family and i ≠ j: if S_j ⊆ A_i, then A_i\S_j ∉ 𝒯.

- *Proof.* B_j ∩ S_j = ∅, so A_i∩B_j ⊆ A_i\S_j, which is a pair. If that pair were T_k, then
  A_i∩B_j ⊆ T_k, contradicting validity.
- (P1) is inherited by both operations of the Ghost Lemma below.
  - Deleting x ∉ U: if S_j−x ⊆ A_i−x with x ∈ A_i, x ∈ S_j, then S_j ⊆ A_i, and the difference
    is unchanged.
  - Restriction: immediate.

**Theorem A_n** [proved by hand]. If |∪_i A_i| ≤ n, then |I| ≤ f(a,b). The B's may use any
number of further points.

- *Proof.*
  1. Embed ∪A_i into the coordinates of F^n and take F = Σ_{P∈𝒯} e_P^*.
  2. Non-T pairs have F = 0, so c_i = Σ_{P∈𝒯, P⊆A_i} e_{A_i\P}.
  3. The coefficient of e_{S_j} in c_i is [S_j ⊆ A_i and A_i\S_j ∈ 𝒯]. This is δ_ij by (P1).
  4. So the c_i are independent.
- This is Theorem R's argument, using the A-sides only. It contains Theorem R.

**Ghost Lemma** [proved by hand]. Let Γ ⊆ ∪A_i be a set of points lying in no T-pair. For R ⊆ Γ
put 𝒮_R = {(A_i\R, T_i) : A_i∩Γ = R}. If every 𝒮_R is c-independent in dimension n − |Γ|, then
the system is c-independent in dimension n.

*Proof.*
1. *Special point.* Take φ(Γ) linearly independent and inside rad F. For the other points, φ and
   F are generic. Write V = span φ(Γ) ⊕ V′ and φ(y) = φ′(y) + γ(y), with φ′(y) ∈ V′ and
   γ(y) ∈ span φ(Γ).
2. *Form of c_i.* Let R_i = A_i∩Γ and A′_i = A_i\R_i. Every Q meeting R_i has F(φQ) = 0, so
   c_i = φ(R_i) ∧ ι_F φ(A′_i).
3. *Leading component.* Expanding φ(y) = φ′(y)+γ(y) gives
   c_i = φ(R_i) ∧ c′_i + (components in the summands φ(R′)∧Λ(V′) with R′ ⊋ R_i).
   Here c′_i = ι_{F|V′} φ′(A′_i) is the c-vector of 𝒮_{R_i} in V′. Also φ′ and F|V′ are generic.
4. *Direct sum.* Λ^{a−2}V = ⊕_{R⊆Γ} φ(R)∧Λ^{a−2−|R|}V′, and φ(R)∧· is injective on Λ(V′).
5. *No dependency.* Suppose Σλ_i c_i = 0. Choose R inclusion-minimal among {R_i : λ_i ≠ 0}. The
   R-component of the sum is φ(R) ∧ Σ_{R_i=R} λ_i c′_i = 0, so these λ_i vanish by the hypothesis
   on 𝒮_R. This is a contradiction. ∎

**Tightness.** The bound is consistent: Σ_r C(|Γ|,r)·g(n−|Γ|, a−2−r) = g(n,a−2), because
g(n,k) = g(n−1,k) + g(n−1,k−1) (Pascal, from the alternating-sum form (I2)). So ghosting loses
nothing in the bound, unlike every inequality-based induction tried before (CALBET.md, attempt 4).

**Theorem A (recursive certificate)** [proved by hand; the recursion is computed]. Call an
A-system *certified* in dimension N if one of the following holds:

- (i) it has at most one item;
- (ii) |∪A_i| ≤ N (Theorem A_n, which only uses (P1));
- (iii) the skew coordinate fold of §5 applies;
- (iv) for some x ∈ ∪A_i lying in no T-pair *of this system*, both {(A_i−x,T_i) : x ∈ A_i} and
  {(A_i,T_i) : x ∉ A_i} are certified in dimension N−1.

A valid family whose A-system is certified in dimension n satisfies |I| ≤ f. The leaves are
proved by (P1); (iv) is the Ghost Lemma with |Γ| = 1.

| set | non-restricted | (ii) alone | recursion (i)(ii)(iv) | + fold (iii) |
|---|---|---|---|---|
| stored | 256 | 22 | 113 | **212** |
| referee seed 1 | 42 | 6 | 25 | **36** |
| hard (D: Theorem O fails for every K ⊇ U) | 3 200 | 0 | 2 927 | **3 190** |
| new stress + near-extremal (§6) | 349 | 118 | 227 | **346** |
| \|X\| = n+1 with U = X (np1, pm) | 64 208 | 0 | 0 | (not run) |

- Sources: `arec.py`, `arec2.py`, `logs/arec_more.out`, `logs/arec2_more.out`.
- Every fold certificate is re-verified over GF(2^16) (`foldA.verify`).
- The recursion cannot start when U = X, because no point is ghostable. That case is §4 and agent
  D's Proposition Q.

**Obstruction: (P1) does not suffice at the leaves** [computed, `p1search.py`]. There are random
P1 A-systems in which every point is a T-point and |∪A_i| = N+1, but which are c-dependent, even
with m > g(N, a−2):

| a | N | example | rank | g(N, a−2) |
|---|---|---|---|---|
| 3 | 5 | m = 6 | 5 | 5 |
| 4 | 6 | m = 20 | 14 | 14 |
| 4 | 7 | m = 27 | 20 | 20 |

The examples are in `data/p1_dependent_*.json`. So the leaves of a ghost recursion lose
information that the conjecture needs: some property of valid families beyond (P1) has to be
carried down. Also, ghosting a single point can genuinely drop the c-rank by one on stuck leaves
(generic rank m, ghost-point rank m−1; 8 of 25 sampled leaves, `crank.py`). So the Ghost Lemma is
a sufficient tool, not an equivalence.

## 3. Lemma N reduces to splitter-free families

**Lemma GS (N-form)** [proved by hand; computed check]. Suppose x ∉ U lies in every Y_i. Let:

- 𝓕₁ = {(A_i−x, B_i) : x ∈ A_i}, of type (a−1, b);
- 𝓕₂ = {(A_i, B_i−x) : x ∈ B_i}, of type (a, b−1).

Both are valid. At the point φ(x) ∈ rad F (and otherwise generic), with rows and columns ordered
(x∈A, x∈B):

> M = [[M(𝓕₁), 0], [∗, M(𝓕₂)]], hence det M = det M(𝓕₁)·det M(𝓕₂).

*Proof.*
1. *Zero block.* For x ∈ A_i∩B_j, every surviving term has x ∈ Q, and F(φx,·) = 0.
2. *Upper-left block.* For x ∈ A_i, x ∉ B_j, expand along φx = e_n to get the meet matrix of
   (A_i−x, B_j) in V/⟨φx⟩.
3. *Lower-right block.* For x ∈ B_j, x ∉ A_i, the same expansion gives the meet matrix of
   (A_i, B_j−x).
4. *Validity of 𝓕₁ and 𝓕₂.*
   - In 𝓕₁: (A_i−x)∩B_j = A_i∩B_j, since x ∈ S_j.
   - In 𝓕₂: A_i∩(B_j−x) = A_i∩B_j, since x ∉ A_i.
   - The T-sets shrink, so the down-sets shrink. ∎

**Numerical check.** det M = det M(𝓕₁)·det M(𝓕₂) at the special point, 75/75 (`split.py`).

**Corollary (reduction)** [proved by hand]. Lemma N for all valid families, for all a,b ≥ 2,
follows from Lemma N for the valid families that are *splitter-free*: no point outside U lies in
all Y_i.

- Lemma N is invariant under (A,B) ↔ (B,A) with transposition, so types with b < a are covered.
- The induction is on a+b. The base a = 2 or b = 2 forces m ≤ 1.
- Merging two non-co-occurring non-U points is a specialisation, so merge-created splitters may
  also be used.

**Coverage.** This shrinks the problem only modestly: 71/256 stored families have a splitter. The
c-form version needs valid (b−1)-test sets for the items with x ∉ Y_i. An exhaustive search shows
these often do not exist at stuck nodes (60/60 sampled), which is why §2 works with A-systems
instead.

## 4. The perfect-matching case: an explicit construction

**Set-up.** |X| = n+1 = 2t, U = X, 𝒯 = {P_1,…,P_t} a perfect matching. These are agent D's
N1-counterexample type. All arcs are pair arcs with non-T labels.

**Theorem E-PM** [proved by hand]. Suppose there is a perfect matching μ of X, disjoint from 𝒯,
such that the arcs (i,j) with A_i∩B_j ∈ μ form an acyclic digraph. Then |I| ≤ f.

*Construction.*
1. 𝒯 ∪ μ is a disjoint union of c ≥ 1 alternating cycles of even length 2s ≥ 4.
2. Give every edge a nonzero weight, then rescale one μ-edge per cycle so that
   Π_{𝒯-edges} = Π_{μ-edges} on that cycle. Call this *balanced*.
3. Let G be the weighted Tutte matrix of 𝒯 ∪ μ. Let φ̄ be a symplectic factor of G, so
   G = φ̄ᵀJφ̄ with d = rank G. Order I by a topological order of the μ-labelled arcs.

*Check.*
- **Rank.**
  - On a cycle v_1…v_{2s}, Gk = 0 reads w_{l−1,l}k_{l−1} + w_{l,l+1}k_{l+1} = 0. So the odd and
    even coordinates are each determined by one free value.
  - Closing up around the cycle is exactly the balance condition. Hence the kernel of each cycle
    block is 2-dimensional, with *every* coordinate nonzero, and the block has rank 2s−2.
  - So d = 2t−2c ≤ n−1.
- **(a)** G_{T} = weight ≠ 0.
- **(c)** A backward arc has a label that is neither in 𝒯 (validity) nor in μ (the order). So G
  vanishes on it.
- **(b)** By the kernel form, (b) needs a kernel vector nonzero at r_i. Every vertex lies on a
  balanced cycle, so this holds.

Proposition 4 then applies. ∎

**Computed** (`pm_mu.py`, `run_pm_mu.py`, `pm_construct.py`).

| what | result |
|---|---|
| perfect-matching families (agent D's `pm_*.jsonl` + the 4 N1 counterexamples) | 21 032 |
| with a good disjoint μ | **21 031** |
| with a μ avoiding every arc label (diagonal) | 8 638 |
| min-label μ already good | 19 309 |

**End-to-end checks of the construction.** These use the referee's meet matrix, M_ij = 0 for
j ≺ i and det M ≠ 0. **754 / 754 pass**:
- the 4 N1 counterexamples (where agent D's generic solver failed);
- the 10 `pm10_5_8` samples (which the Proposition E solver failed at 20 s);
- 300 families at (3,6), 300 at (4,5), 80 at (5,8) and 60 at (6,7) (`logs/pm_construct_*.out`).

**The exception, and what it shows** (`data/pm_no_disjoint_mu.json`, (4,5), m = 13, from
`pm_4_5.jsonl#1427`).
- Every one of its 24 good μ ≠ 𝒯 shares a 𝒯-edge, and that edge contains some r_i. So the
  balanced construction fails (b) there.
- **The disjoint strengthening of agent D's conjecture is false.** D's form, which allows shared
  edges, still holds on this family. The family is certified by D's Pfaffian completion (`pfmu`,
  d = 6) and by the Proposition E solver (d = 6, no ghosts).

**What would close |X| = n+1.**
- *Generic Pfaffian route.* Take H = the complement of the backward labels, and G generic on the
  hypersurface Pf_H = 0. If Pf_H is irreducible, the kernel bivector (Pf(G_{−u−v}))_{u,v} cannot
  vanish identically on it, because it has lower degree. Then r is in the kernel support whenever
  H−r−v has a perfect matching for some v.
- *Remaining combinatorics.* What is left is D's matching conjecture plus this irreducibility or
  support condition [open].

## 5. Diagonal classes (ghosts in the radical, Tutte form)

All three results below take G = the weighted Tutte matrix of 𝒯, with rank r ≤ n, and put the
non-U points in rad F. Every off-diagonal term then vanishes by validity alone, for every order:
a term needs a T-pair Q ⊇ A_i∩B_j.

- **Theorem U♯** [proved by hand].
  - *Statement.* If for every i either rank G[Y_i∩U] = r or
    rank G[Y_i∩U] = rank G[B_i∩U] + (a−2), then |I| ≤ f. This is Proposition E with Z = B,
    using (b♯).
  - *Coverage.* Stored 36/256 (Theorem U alone: 2), referee 11/42, hard 59/3 200
    (`usharp.py`).
- **Theorem U♮** [proved by hand].
  - *Statement.* Let 𝒯 be a matching with 2t ≤ n. The U-images are hyperbolic basis vectors,
    and a computation gives rank φ(Z) = |Z∩U| + rank ψ(Z\U), where ψ is the radical component
    of the non-U points. So the certificate exists **iff** there is ψ : X\U → F^{n−2t} with
    ψ(S_i\U) independent modulo span ψ(C_i\U) for every i. This is a pure linear-matroid
    condition.
  - *Coverage.* Coordinate colourings give 7/46 matching families (`unat.py`).
- **Theorem U♯⁺** (free test sets) [proved by hand].
  - *Statement.* It suffices that each j has its own B̂_j ⊇ T_j with B̂_j∩A_j = T_j, such that no
    T-pair P has A_i∩B̂_j ⊆ P ⊆ A_i (i ≠ j), and the U♯ rank condition holds for (A_j, B̂_j).
    This condition is **local in j**.
  - *Coverage.* Stored 58/256, referee 15/42 (`uplus.py`).

**A-only coordinate fold** [proved by hand].
- *Statement.* Let π : ∪A_i → [n] be injective on every A_i, with an acyclic "bad" relation
  bad(i,j) ⇔ π(A_i) = π(S_j) ⊔ π(T_k) for some k. Then |I| ≤ f.
- *Proof.* Take φ = e_π, F = Σ_{P∈π𝒯} e_P^*, and test covectors e^*_{πS_j}.
- *Coverage.* Unlike the earlier fold of CALBET.md, rainbow on Y_i is not needed and only the
  A's matter. SAT plus a cycle-cut loop (`foldA.py`) gives 162/256 stored (symmetric) and
  185/256 (skew).

All of these are diagonal or rigid, and none is universal. Agent D's Example 9 shows that any
universal rule must use a non-trivial order.

## 6. Stress tests and obstructions to uniform rules

**Stress families** (`gen_stress.py`; item 0 with Y₀∩U = T₀; random greedy plus local search;
150 s per parameter set).

| (a,b,N) | max m found | C(n−2,a−2) | f |
|---|---|---|---|
| (4,4,8–10) | 6 | 6 | 14 |
| (4,5,9) | **11** | 10 | 20 |
| (4,6,10) | **16** | 15 | 27 |
| (5,5,10) | 20 | 20 | 48 |
| (5,6,11) | 29 | 35 | 75 |
| (6,6,12) | 49 | 70 | 166 |

**Proposition (the all-ghost rule fails)** [proved by hand, for the computed families].
- *Claim.* A valid family with a stress item and m > C(n−2,a−2) has no Proposition-4 data in which
  every non-U point is a ghost. This also holds under (b♯) with generic ρ.
- *Proof.*
  1. (b) at item 0 forces d = 2. Under (b♯), the second alternative needs φ̄(S₀) independent,
     but S₀ consists of ghosts.
  2. A rank-2 form gives rank ι_F = C(n−2,a−2) < m.
- *The families.*
  - The five families with m > C(n−2,a−2) are in `data/stress_exceed.json`.
  - The referee's validity check and the stress property were re-checked.
  - All are certified by Proposition E with **no ghosts**: d = 6 at (4,5) and d = 8 at (4,6).
- *Consequence.* The candidate rule "ghosts = all non-U points" (and the d = 2 picture behind the
  stress point) is refuted. Live non-U points are necessary.

**Near-extremal families with excess |X|−n ≥ 2** (`gen_near.py`: tight example minus r items,
regrown on new points). Examples: (4,6,10) m = 24/27; (5,6,11) 57/75; (5,7,12) 90/110.

**Proposition E solver on these.** It certified 348 of the 349 stress and near families
(`logs/propE_stress_near.jsonl`, end-to-end checked). The remaining one,
`data/hard_stress_6_6.json` ((6,6), m = 48, |U| = 4), was a search miss: agent D's `tri.solve`
certifies it (d = 4, no ghosts), and so does the proved recursion of §2.

**Uniform order rules** (`ordertest.py`; a fixed order only, then ghosts none/forced/all, every d,
6 generic placements; 300 stored + referee + N1-counterexample families).

| rule | certified |
|---|---|
| D's min-feedback greedy (no noise) | 294 |
| by \|A_i∩U\| ascending | 291 |
| by \|S_i∩U\| ascending | 291 |
| by \|C_i∩U\| descending | 292 |
| by T-pair, lexicographic | 271 |
| by \|A_i∩U\| descending | 272 |
| reverse greedy | 271 |
| any of the above | 298 |

**No canonical order rule is universal.** Each fails on some family where another succeeds.
Families with m > 80 were excluded, so N1 counterexamples #2 and #3 are not in the 300. Two
families are handled by no rule:
- N1 counterexample #1, which §4 certifies;
- the stored family `data/fams_a5_b5_N9.json#5`, with |X| = n+1 and U = X, which agent D's
  randomised search certified.

**Mining agent D's certificates** (`../d/logs/tri_*.jsonl`).

| certificates | d = max even ≤ n | d = max − 2 | no ghosts |
|---|---|---|---|
| stored (345) | 253 | 87 | 251 |
| hard (4 100) | 1 872 | 1 965 | 1 547 |

- The value of d is not determined by (a,b,|X|,|U|).
- Ghosts are optional in most families.
- The non-generic (Pfaffian or balanced) placements are *necessary* in the perfect-matching case,
  since Pf G = 0 is forced there.
- So no rule of the form "generic placement in prescribed complements" can be universal.

## 7. Sharpest open statements

1. **Question 10, in the form of Proposition E** [open]. Every valid family admits (≺, φ, F, Z)
   satisfying (E1)–(E3).
   - *Evidence.* No failure in about 25 900 families, counted with some overlap. That is D's
     4 518, plus 349 new stress and near-extremal families, plus the 21 032 perfect-matching
     families via §4.
   - *Proved classes.*
     - Theorems R, U, U♯, U♮, U♯⁺ and A_n;
     - every family with a closed recursion in Theorem A (a computable, proof-producing test);
     - Corollary D2;
     - Theorem E-PM.
2. **Splitter-free Lemma N** [open]. By §3 it suffices for the whole conjecture.
3. **Perfect-matching case** [open, combinatorial]. Agent D's matching conjecture, together with the
   kernel-support condition of §4, gives |X| = n+1 completely once combined with Proposition Q and
   Corollary O1. The disjoint form of the conjecture is false (§4).
4. **The missing ingredient** [open]. A combinatorial property of valid families, stronger than
   (P1), that is inherited under ghost deletion and restriction and holds at U = ∪A_i leaves. §2
   shows that (P1) alone is not enough.

## Files (`compute/calbet/e/`)

**Solvers and criteria**
- `ecommon.py`: loader for every family set (stored, referee, cex, D's hard / np1 / pm, any
  jsonl).
- `propE.py`: Proposition E solver and the independent verifier `cverify`.
- `tri_e.py`: side-choice wrapper of D's solver.
- `run_e.py`: parallel runner (11 workers).
- `bside_check.py`: the two meet expansions agree.
- `usharp.py`, `unat.py`, `uplus.py`: Theorems U♯, U♮, U♯⁺.
- `foldA.py`: A-only fold (SAT, skew via cycle cuts, with verifier).
- `arec.py`, `arec2.py`: Theorem A recursion (proved leaves).
- `split.py`, `split_c.py`, `split_hybrid.py`: Lemma GS (N-form factorisation check, c-form
  variants with B-exchange and merges).
- `crank.py`: c-vector ranks, generic and at ghost points.
- `p1search.py`: P1 obstruction search.
- `pm_mu.py`, `run_pm_mu.py`, `pm_construct.py`: Theorem E-PM (good-μ counts, explicit balanced
  Tutte certificate, end-to-end).

**Generators**
- `gen_stress.py`, `gen_stress_util.py`, `stress_check.py`;
- `gen_near.py`;
- `ordertest.py`.

**Data** (`data/`)
- `stress_exceed.json`;
- `stress_near_sample.jsonl`;
- `hard_stress_6_6.json`;
- `pm_no_disjoint_mu.json`;
- `p1_dependent_*.json`.

**Logs.** `logs/`, JSON lines, relative names only.
