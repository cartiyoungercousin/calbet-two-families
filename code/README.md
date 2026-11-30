# Code guide

Each folder goes with one file in `../notes/`. The notes call this directory `compute/calbet/`, which was its name when the work was done. Most folders have their own `data/` (stored families, usually JSON or JSONL) and `logs/` (raw output the notes quote).

| Folder | Notes | What it covers |
|---|---|---|
| `./` (top-level scripts), `data/`, `logs/` | `CALBET.md` | Round 1: the naive checker `check.py`, Lemma R (`rank_dg.py`, `rank_all_graphs.py`), the CP-SAT model `model.py`, first Lemma N experiments |
| `b/` | `CALBET_DATA.md` | Computational track: SAT models on general ground sets, exact maxima, adversarial searches |
| `c/` | `CALBET_C.md` | Lemma N and the meet matrix, tropical and low-rank tests |
| `d/` | `CALBET_D.md` | Lemma N1 (refuted and repaired), the external Proposition 4 |
| `e/` | `CALBET_E.md` | Question 10 and the experiments behind it |
| `f/` | `CALBET_F.md` | Splitter-free base case, reductions, core certification |
| `g/` | `CALBET_G.md` | Ground sets of size n+1 with U = X, Theorem Q♯ |
| `h/` | `CALBET_H.md` | Cores outside that case |
| `i/` | `CALBET_I.md` | Saturated perfect-matching case, Lemma V, Theorem D′; `i/data/sat.jsonl` holds the stored saturated families |
| `j/` | `CALBET_J.md` | Excess cores on n+2 or more points |
| `k/` | `CALBET_K.md` | Hole 1 (perfect-matching obstruction), Conjecture K |
| `l/` | `CALBET_L.md` | Hole 2, push-out and L11 |
| `m/` | `CALBET_M.md` | Conjecture T, singular pencils, Lemma K4 |
| `n/` | `CALBET_N.md` | Global-hyperplane certificate, Conjecture N |
| `referee/` | `CALBET_REFEREE.md` | Referee round 1 (CALBET, CALBET_C) |
| `referee2/` | `CALBET_REFEREE2.md` | Round 2 (Proposition 4, D, E, F) |
| `referee3/` | `CALBET_REFEREE3.md` | Round 3 (G, external P6, H) |
| `referee4/` | `CALBET_REFEREE4.md` | Round 4 (I, J, the 245 excess cores); `r4lib.py` is also used by `referee5/` and `n/` |
| `referee5/` | `CALBET_REFEREE5.md` | Round 5 (K, L) |

The referee folders share no code with the agent folders. They only read the agents' stored families.

Scripts are run from inside their own folder or from here, as their docstrings say. The `.sh` files in `referee3/` call `py -3.14`, the Windows launcher; replace it with `python3` elsewhere.

A few large regenerable files are not committed: `i/data/new_sat.jsonl` (committed compressed as `i/data/new_sat.jsonl.gz`; see the top-level README) and `n/chunks/`.
