# Calbet two-families conjecture: agent M (round 6): Conjecture T, singular pencils, Lemma K4

Setting and notation as in `CALBET_BARRIER_V3.tex` §4 and `CALBET_K.md` round 5. P = {x, x′}, Π = Π_P,
t = |Π|, K = X∖P, S^x(a′) = Σ_{w∈K} a′_w N_w (Schur complement of M_0(x) on Π), N_w = I + L_w.
A **double failure** at P means det M_0(x) ≡ 0 and det M_0(x′) ≡ 0 (generic a′, β).
**Conjecture T** (round 5): every double failure is type A with the same p at both orientations,
i.e. there are p ∈ Π and J, J′ ⊆ Π∖{p} with S^x[Π∖J, J∪{p}] ≡ 0 and S^{x′}[Π∖J′, J′∪{p}] ≡ 0.

Tags: **[proved by hand]**, **[cited]** (published theorem, statement from the source abstract or
citing papers, full text not re-read), **[computed exact]** (polynomial identity checked symbolically
over GF(2)[a′, β]), **[computed]** (random GF(2^16) evaluation, two implementations; a nonzero value
certifies ≢ 0, and "≡ 0" is Schwartz–Zippel with ≥ 30 points), **[heuristic]**.
Code: `compute/calbet/m/`. Data: `compute/calbet/m/data/`. Logs: `compute/calbet/m/logs/`.

## Headline

**T FALSE: example.** Two Hole-1 families, both literally valid with every PM edge occurring as a T:
- a (5,8) family with m = 68 and core m = 22, t = 5;
- a (6,7) family with m = 110 and core m = 23, t = 5.

In both, D′ fails at both orientations of P = {0,1}, and the failure is **not** type A at x′ = 1. In the (6,7) family it is not type A at x = 0 either, and at x = 0 the space span{N_w} is **not a compression space at all**: this is certified (§3). The double failure was checked exactly, by symbolic det M_0 ≡ 0 for both cores.
`data/T_fail_5_8.jsonl`, `data/T_fail_6_7.jsonl` (core first, extension second).

What survives in every example at a ≥ 5 is the weaker statement that K4 actually needs:
**Conjecture T\*** — every double failure at P contains a Π item p with S^x_pp ≡ 0 ≡ S^{x′}_pp,
equivalently (§2, L1) (F∖Π_P) ∪ {p} is itself a Conjecture-K counterexample.
- T\* is **false at (4,5)**, with exact 9- and 10-item examples, `data/Tstar_fail_4_5.jsonl`. So no argument that ignores a ≥ 5 can prove T\*.
- At (5,6) no double failure at all was found in about 3.7·10^6 distinct x-failing states.
- At (5,8) and (6,7), T\* held in every state visited: 1.19·10^6 double-failing states plus 1.3·10^4 met on x-failure walks, all anchored at a K-counterexample seed (§4.1).

## 1. The cited theorems and their dimension hypotheses

Here 𝒮 ⊆ M_t(F) is a linear space whose generic rank is r = t − 1 (corank 1).
- **[cited] Dieudonné (1949).** A singular space has dim ≤ t(t−1). Equality holds iff there is a common kernel vector or a common left kernel vector.
- **[cited] Flanders (1962); Meshulam (1985) for all fields.** If rank ≤ r then dim ≤ rt. Equality holds iff the space is of the two elementary compression types.
- **[cited] Atkinson–Lloyd (1980), "Large spaces of matrices of bounded rank", Quart. J. Math. 31.** If |F| > r and dim > rt − r + 1, then the space is of an elementary compression type. Dimension exactly rt − r + 1 is also classified.
  - de Seguins Pazzis (2015) extends this to all fields except (t, r, F) = (3, 2, F_2).
  - For corank 1 the hypothesis reads dim ≥ (t−1)² + 2.
- **[cited] Fillmore–Laurie–Radjavi (1985), Linear Multilinear Algebra 18.** A singular space with dim > t² − 2t + 2 has a common null vector, either of the space or of its transpose.
- **[cited] Atkinson–Lloyd (1981) and Atkinson (1983), "Primitive spaces of matrices of bounded rank" I, II; Eisenbud–Harris (1988), J. Algebra 115.**
  - Every bounded-rank space is obtained from a primitive one by compressions.
  - Rank ≤ 1 spaces are compression spaces.
  - Rank ≤ 2 primitive spaces are of 3×3 alternating type.
  - (These results are stated over large or algebraically closed fields; char 2 is not separately checked here.)

**What our pencils give** [computed, `tcheck.py`, `logs/tcheck_*.log`]. dim span{N_w} ≤ |K| = n − 1.
- In every stored multi-Π failure, dim span{N_w} = 10 = |K|: (5,8) with t = 38, 41, and (6,7) with t = 54–64.
- The threshold (t−1)² + 2 is then 1 371 to 3 971.
- So for t ≥ 4 **none of these theorems applies**, whatever the family.
- They apply only for t ≤ 2 (rank ≤ 1: always a compression) and for t = 3 (rank 2: a compression, or the 3×3 alternating type).
- The task's "a large-dimensional singular space is a compression" route is therefore closed from the start. The examples in §3 show the conclusion itself is false.

## 2. Hand-proved facts

- **L1 (principal submatrices) [proved by hand].**
  - Statement: for Π′ ⊆ Π, S^x[Π′, Π′] is the Schur complement of M_0(x) for the subfamily (F∖Π) ∪ Π′.
  - Proof:
    - Classes relative to P depend only on the item itself.
    - M_0 of the subfamily is the principal submatrix of M_0 on Π′ ∪ α ∪ β.
    - Its Schur complement uses only the rows and columns Π′ of the off-diagonal blocks and the same α∪β block. ∎
  - Consequence: det M_0^{sub}(x) = det D_α det D_β det S^x[Π′, Π′]. Subfamilies of strong-valid families are strong-valid, and T_p = P stays present.
- **Lemma K4, re-derived [proved by hand; refereeing self-check].**
  - Statement: if type A holds at x and at x′ with the same p, then S^x_pp ≡ 0 ≡ S^{x′}_pp, because (p,p) lies in the zero block, since p ∈ Π∖J and p ∈ J∪{p}.
  - By L1 with Π′ = {p}, (F∖Π_P) ∪ {p} fails D′ at both orientations of P with |Π_P| = 1. That is a Conjecture-K counterexample. ∎
  - The proof uses **only** the two zero diagonals. So the right hypothesis is T\*, and in fact **K4 is an equivalence**: (F∖Π)∪{p} is a K-counterexample ⟺ S^x_pp ≡ S^{x′}_pp ≡ 0.
  - No gap was found. Notes:
    - a′, β are independent at each orientation, but both identities are polynomial identities, so nothing changes;
    - D_α and D_β are nonzero diagonal;
    - deleting Π items changes no class.
  - **Test on all stored data [computed]:**
    - 20 of 20 double-failing (family, pair) instances, from `k/data/*.jsonl`, satisfy T, and for each the K4 conclusion was confirmed;
    - (F∖Π)∪{p} fails at both orientations with the referee-4 M_0 + det and with the independent walk-built pencil (`tlib.py`);
    - in 28 of 28 cross-checks, tlib's N_w agree entry by entry with the elimination Schur complement of `k/schurdiag.py`.
- **L2 (type A is a reachability property) [proved by hand].**
  - Let G(S) be the digraph on Π with an arc i→j iff S_ij ≢ 0 (a loop iff S_ii ≢ 0).
  - Statement: type A holds at p (for some J) ⟺ p lies on no directed cycle of G(S), loops included. Then the minimal J is the set of proper ancestors of p.
  - Proof:
    - The condition says every arc into J∪{p} starts in J. So J ⊇ Anc(p), and p ∉ J forces p ∉ Anc(p).
    - Conversely, J = Anc(p) works when p ∉ Anc(p). ∎
  - An arc of G is certified by a single nonzero evaluation. So "p lies on a cycle", and hence "not type A at p", is an exact certificate.
- **L3 (Frobenius–König) [proved by hand].** If at most one diagonal entry of S vanishes identically, then S has a zero block of size k × (t−k+1) ⟺ S is type A.
  - Proof: let the block have rows R and columns C. The diagonal entries on R∩C vanish, and |R∩C| ≥ 1.
  - With |Z| ≤ 1 this forces |R∩C| = 1 and R∪C = Π. Set J = Π∖R. ∎
- **L4 (non-compression certificate) [proved by hand].**
  - Let 𝒮 have corank 1, with U_R = span of generic kernel vectors and U_L that of left kernel vectors.
  - If 𝒮V ⊆ W with dim V = k and dim W = k − 1, then:
    - U_R ⊆ V;
    - 𝒮U_R ⊆ W;
    - U_L ⊆ W^⊥, because the induced map F^t/V → F^t/W is not onto and the left kernel is 1-dimensional;
    - 𝒮^T U_L ⊆ V^⊥.
  - Hence dim 𝒮U_R + 1 ≤ k ≤ t − dim 𝒮^T U_L.
  - Rank t − 1 rules out compressions with a deficiency other than 1. So if dim 𝒮U_R + dim 𝒮^T U_L ≥ t, then 𝒮 is **not a compression space**.
  - Vectors taken from kernels at sample points of rank t − 1 lie in U_R and U_L, so computed dimensions are lower bounds and the test is sound.
  - The only randomness is one specialised β. A compression over K(β) would survive a generic specialisation.
- **L5 (orientation swap) [proved by hand].** x ↔ x′ swaps α and β, but it does **not** transpose walks.
  - A 2-step excursion i→α_k→j (respectively i→β_l→j) is the same pair of arcs at both orientations. At x the variable a′ sits on the x-labelled arc; at x′ it sits on the x′-labelled arc, and the other arc carries β.
  - The 3-step walks use α→β arcs at x and β→α arcs at x′.
  - So no symmetry carries the special item p from S^x to S^{x′}. The (4,5) examples below have different zero-diagonal items at the two orientations, or none at all.

## 3. The examples [computed exact unless noted; `verify.py`, `pencil2.py`]

| family | m | t, \|α\|, \|β\| | det M_0(x), det M_0(x′) | x | x′ | K-cex p? | file |
|---|---|---|---|---|---|---|---|
| (4,5) b | 9 | 3, 3, 3 | ≡ 0, ≡ 0 exact | type A (p = item 0, zero row) | **type L** (common left kernel, non-coordinate) | **none** | `Tstar_fail_4_5.jsonl#1` |
| (4,5) a | 10 | 4, 3, 3 | ≡ 0, ≡ 0 exact | type L, **no zero diagonal** | common left/right kernel, non-coordinate | **none** | `Tstar_fail_4_5.jsonl#0` |
| (5,8) core | 22 | 5, 9, 8 | ≡ 0, ≡ 0 exact | type A (p = item 0) | compression (3,2), V not coordinate; item 0 on a cycle | item 0 | `T_fail_5_8.jsonl#0` |
| (5,8) Hole-1 extension | 68 | same hard part | same | same | same | item 0 | `T_fail_5_8.jsonl#1` |
| (6,7) core | 23 | 5, 9, 9 | ≡ 0, ≡ 0 exact | **certified non-compression** (dims 4/4 and 4/4: needs 5 ≤ k ≤ 1); not type A | compression (3,2), not coordinate | item 0 | `T_fail_6_7.jsonl#0` |
| (6,7) Hole-1 extension | 110 | same hard part | same | same | same | item 0 | `T_fail_6_7.jsonl#1` |
| (6,7) walk state | 47 | 24, 12, 11 | ≡ 0 [computed, 30 points] | **certified non-compression** (17/17 and 7/7: needs 18 ≤ k ≤ 17) | compression (16,15), not coordinate | item 0 | `logs/cand67.jsonl#0` |

How each check was made:
- The extensions add only o-items for P, so M_0(P) is unchanged. Every PM edge is a T, and the families are strong- and literally valid.
- "Exact" means det M_0 ≡ 0 as a polynomial over GF(2)[a′, β] (sympy, matrix built from the brief's definition). The referee-4 M_0 gave 0 at 6 more random points.
- The K-cex column was checked exactly for every p ∈ Π. In the (4,5) examples, no (F∖Π)∪{p} fails at both orientations, in agreement with exact Conjecture K at (4,5).
- Non-compression and the pencil types were computed with N_w built both ways (tlib walks, and referee-4 M_0 + elimination Schur), and the two agree.

**Reading.**
1. "Every failure is a compression space" (round 5) is **false**. The (6,7) core is a 5×5 corank-1 pencil with no compression, so it has a primitive part.
2. "Coordinate" is false even when a compression exists. The (5,8) and (6,7) x′ spaces are compressions (3,2) with a kernel span supported on 4 coordinates.
3. Conjecture T is false at a = 5, 6, inside the Hole-1 setting. The failure of T is certified exactly: item 0 lies on a cycle of G(S^{x′}), and every other Π item has a nonzero diagonal, so type A is impossible at x′ (L2).
4. These examples were grown from the round-2 K-counterexample seeds. They keep the seed item as a K-counterexample, so T\* still holds in them.
5. All the round-5 evidence for T at t ≥ 2 (the m = 79 and growPi families) was grown the same way. It never tested double failures without a K-counterexample item.

## 4. Searches [computed; `nsearch.py`]

`nsearch.py` runs a neutral random walk over strong-valid families of hard items for P.
- Moves add or delete one item.
- A move is kept only if x still fails (mode "single"), or both orientations still fail (mode "double").
- Every new state is tested.

| run | seeds | result |
|---|---|---|
| (4,5) single, report double failures | agent I's failures #1, #3 | double failures found within seconds (6 recorded); none contains a K-cex item (Conjecture K exact at (4,5)) → **T\* false at (4,5)** |
| (5,6) single, report double failures | the 4 round-2 only-x-failing configurations | 4 × 900 s: 9.2·10^6 steps, 3.78·10^6 distinct x-failing states, **0 double failures** |
| (5,8) double, report T-violations | the K_5_8 configuration | 1.07·10^5 distinct double-failing states; T-violations found (t = 15, 16) |
| (6,7) double, report T-violations | K_6_7 #1 | 6 571 distinct double-failing states; T-violations found (t = 24, 25) |
| (5,8), (6,7) double, report T\*-violations | K_5_8 (two seeds), K_6_7 #1–#4 | see §4.1 |

### 4.1 T\* searches [computed; heuristic as evidence]

| mode | (a,b) | seeds | distinct states | double failures tested | T\*-violations |
|---|---|---|---|---|---|
| double (walk keeps both failing) | (5,8) | K_5_8 × 2 | 371 792 | 371 792 | **0** |
| double | (6,7) | K_6_7 #1–#4 | 821 406 | 821 406 | **0** |
| singleT (walk keeps x failing) | (5,8) | K_5_8 | 350 157 | 13 112 | **0** |
| singleT | (6,7) | K_6_7 #1–#4 | 1 599 277 | 67 | **0** |

**Caveat.** These walks are anchored. In both minimised cores, deleting the seed's K-counterexample item kills the failure at **both** orientations. So T\* is not tested away from a K-counterexample seed at (5,8) and (6,7).

The only double failures known without a K-counterexample item are at (4,5). They grow out of agent I's single-orientation failures, which are not built from a |Π| = 1 configuration. At (5,6), single-orientation-failing networks of 3.78·10^6 states contain no double failure. A search that starts at (5,8) or (6,7) from x-failures **not** built from a K-counterexample (for example multi-Π x-only failures) is the natural next test of T\*.

## 5. Status of the programme after this round

- **Task 1, Conjecture T: refuted** at (5,8) and (6,7), inside the section's setting. The singular-space theorems cannot apply: they need dim ≥ (t−1)² + 2, while dim span{N_w} ≤ n − 1. Their conclusion, "compression space", is itself false for some failures.
- **Task 2, Lemma K4: correct, and an equivalence.** It needs only T\* (one common zero diagonal), not type A. It was verified on 20 of 20 stored double failures and on every new example.
- **Task 3** (three pairs at single Π) was **not started**: its hypothesis T is false. T\* is the replacement hypothesis.
  - Even T\* does not reduce K-two to the |Π| = 1 searches of round 3 exactly.
  - Each pair's K-counterexample lives in its own subfamily (F∖Π_{P_i}) ∪ {p_i}.
  - Deleting Π_{P_i} removes α/β items of the other pairs, which can destroy their failures.
- **Sharpest open statement** (this round):
  - **T\***: for a ≥ 5, every double failure at P has a Π item p with S^x_pp ≡ 0 ≡ S^{x′}_pp.
  - Status: false at (4,5); unrefuted at (5,8) and (6,7) in the searches of §4.1; vacuous so far at (5,6), where no double failure is known.
  - Any proof must use a ≥ 5, and it cannot go through compression structure.
