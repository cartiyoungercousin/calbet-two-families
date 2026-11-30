# Calbet's two-families conjecture: partial results

The conjecture is still open and is not proved here. This repository has the partial results that are proved, the two statements that would finish it, the computational evidence, and the code to check it. I stopped working on it on 27 November 2026.

The write-up comes in two versions. The short notes are [`paper/calbet_writeup.pdf`](paper/calbet_writeup.pdf), about 6 pages: the statement, the results, the main idea with one worked proof, and the open problems. The full proofs are in [`paper/calbet_full_notes.pdf`](paper/calbet_full_notes.pdf) (33 pages). Both are informal notes collecting what I found, not formal papers, and neither has been submitted anywhere. A short brief on the remaining gaps is [`paper/CALBET_BARRIER_V3.pdf`](paper/CALBET_BARRIER_V3.pdf).

## The problem

Let b ≥ a ≥ 2 and n = a + b − 2. Take pairs of sets (A_i, B_i), i ∈ I, with

- |A_i| = a, |B_i| = b, and T_i = A_i ∩ B_i of size exactly 2;
- A_i ∩ B_j ⊄ T_k for all i ≠ j and all k (k may equal i or j).

Calbet conjectured that then

  |I| ≤ f(a,b) = Σ_{c=2}^{a} 2^{c−2} · C(a+b−2c, a−c).

The bound is tight. Bollobás's two-families theorem is the case where A_i ∩ B_i is empty, A_i ∩ B_j is not, and the bound is C(a+b, a). Calbet's conjecture asks what happens when every A_i ∩ B_i has size 2. The quantifier on k matters: if k only ranges over indices distinct from i and j, the bound fails already at a = b = 2 (a triangle gives 3 > 1).

Sources: Calbet, arXiv 2302.13389 (*Electron. J. Combin.* 31(4), 2024); Problems from BCC30, arXiv 2409.07216, §30.4; open problems for Imre Leader's 60th birthday, arXiv 2310.18163, Problem 3.

## What is proved

All of these passed one of five referee rounds (see "How this was done" below). Where a referee asked for a fix, the full notes state the corrected version.

| Result | Statement |
|---|---|
| Theorem R, Lemma R | The bound holds when all sets lie in a ground set of size n. Calbet states this case; I know of no published proof. The proof is a rank bound in the exterior algebra over GF(2). |
| Theorem 4 | The bound holds for a ≤ 4, on every ground set. |
| Theorems U, U*, C1, O′, O3; Corollary O1 | Structural criteria. In particular, on a ground set of size n+1 the bound holds unless every point lies in some T_k. |
| Theorem Q♯ | Ground set of size n+1 where the T-pairs cover every point but do not form a perfect matching. With the above, this settles every size-(n+1) case with a+b even. |
| Reductions | Splitter, merge, shrink/exchange, MD_k, and P6 (a split T-pair). Together they reduce the conjecture to irreducible "cores". |
| Proposition 4 | A triangular symplectic certificate. This came from an outside note. It was re-derived and refereed. |
| Lemma V, Theorem D′ | Perfect-matching case on n+1 points: the bound follows if one determinant, det M₀(x), is not identically zero at one orientation. |
| J1, J3–J5; L0–L4, L6, L8, L9, L11 | Cores on more than n+1 points. A push-out step lowers the excess by one at the determinant level. By L11 only the A-sides matter. Every stored core reduces to refereed endpoints. |
| K1, K1′, K3 | Bounds and certificates in the perfect-matching case. K1′ is computer-assisted and covers (5,6) only. |

The full notes also prove that Conjecture D′ plus an A-side compression conjecture imply the full conjecture. That assembly step has not been refereed.

## What is open

Two statements remain, both about saturated families.

1. **Conjecture D′.** In a perfect-matching family on n+1 points, some T-pair has an orientation with det M₀(x) not identically zero. It can fail at one T-pair, and at two at once. It never failed at three in the exact searches. Every structural shortcut I tried was refuted: Conjecture K, Conjecture T, and simple rules for picking the T-pair.
2. **A-side compression.** Every family on n+2 or more points can be pushed onto fewer points, keeping the A-sides, with a valid completion. With L11 this would reduce gap 2 to gap 1. For excess ≥ 2 nothing is known beyond the stored cores.

Among ground sets of at most n+1 points, the smallest open case is (a,b) = (5,6) on 10 points. The maximum there is between 69 and 79, and f(5,6) = 75.

The last round (round N, after the full notes were written, in [`notes/CALBET_N.md`](notes/CALBET_N.md)) tested a certificate from an outside note. It turns gap 1 into one cleaner statement, Conjecture N: in the perfect-matching case, some linear combination of the 0/1 matrices E_x is nonsingular, where (E_x)_ii = [x ∉ T_i] and (E_x)_ij = [x ∈ A_i ∩ B_j] on pairs with |A_i ∩ B_j| = 2. It holds on all 26,915 stored saturated families and on every family where D′ fails. A local version of the test fails exactly where D′ fails in the hard families, so a proof still needs a global argument. The round-N lemma on the corank of E_x is a hand proof and has not been refereed. (Round N's "Lemma N1" is a different statement from the earlier Lemma N1 that the full notes list as refuted.)

## Computational evidence

No counterexample turned up in about 2 × 10⁵ adversarially generated families (SAT and CP-SAT models, greedy and random searches). Every family quoted in the notes was re-checked by a deliberately naive checker, `code/check.py`. Exact maxima were computed where the solvers finished, and they always equal f. Families that do not fit on n points came out 2 to 4 below f in every case computed. [`notes/CALBET_DATA.md`](notes/CALBET_DATA.md) has the details.

Random determinant tests are over GF(2^16). A nonzero value is an exact certificate for that family. A zero value is only evidence, so the scripts try several random points before reporting one.

## How this was done

I ran the exploration as rounds of AI agents (Claude). Each round wrote its notes and code (`notes/CALBET_C.md` to `CALBET_N.md` and `code/c/` to `code/n/`). Each claim was then checked by separate AI referee passes that re-derived the proofs by hand and re-implemented the checks in fresh code that shares nothing with the agents' scripts (`notes/CALBET_REFEREE*.md`, `code/referee*/`). "Refereed" in this README means that process. No human referee has checked the work. Three ideas came from separate AI agent runs that worked sandboxed from the main rounds, and the notes mark them as external: Proposition 4, Theorem P6, and the round-N certificate.

## Rerunning the main checks

Python 3 (I used 3.14). The searches need `ortools`, `python-sat`, `numpy`, `scipy` and `networkx`. The quick checks below use only the standard library. Run from `code/`:

```
cd code

# the extremal example has exactly f(a,b) pairs and is valid, for a <= 6, b <= 8
python check.py

# check any stored family with the naive checker
python check.py b/data/addout_a4_b4.json

# Lemma R, exhaustively: rank over GF(2) <= f for every graph on n = 6 points (2^15 graphs)
python rank_all_graphs.py 6 2

# referee round 1: the counting identities and Lemma R over GF(2^16)
python referee/t1_ident_lemmaR.py

# every valid family on 6 points for (a,b) = (3,4): no family beats f
python referee/t5_exhaustive.py 3 4 6 6

# exact maximum for (3,4) on 6 points with CP-SAT (writes data/opt_a3_b4_N6.json)
python model.py 3 4 6 60

# Conjecture N on the 8,018 saturated families in the repo (about 30 s)
python n/hyperB.py i/data/sat.jsonl B
```

The other 18,897 saturated families are in `code/i/data/new_sat.jsonl.gz` (6 MB compressed, 54 MB unpacked):

```
gunzip -k i/data/new_sat.jsonl.gz
python n/hyperB.py i/data/new_sat.jsonl B
```

Each referee script states its usage in its docstring. [`code/README.md`](code/README.md) says which folder goes with which round of notes.

## Layout

- `paper/`: the short notes, the full notes and the brief, LaTeX source and PDF.
- `notes/`: working notes from each round (`CALBET.md`, then `CALBET_C.md` to `CALBET_N.md`), the computational track (`CALBET_DATA.md`), and the five referee reports (`CALBET_REFEREE*.md`).
- `code/`: checkers, generators, solvers and certificates, with their data and logs. The notes cite this folder as `compute/calbet/`.

## Licence

MIT, see [`LICENSE`](LICENSE). That covers the code, the notes and the write-up.
