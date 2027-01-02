# Weights in the local condition: does any weight work for diamond or silicon?

Floats at small cutoffs; nothing here is a proof. Theory: `notes/lda-lower-bound.md`. Density and Hamiltonian: `../lda_modified_gap/study.py`
(exchange only, no correlation, GTH-PADE pseudopotentials, full zone replaced by a k-grid).

`weights.py` tests condition (D): for every occupied band i and every k,
Q[H − ε_i − (8/9) c λ_i r^(−2/3) ρ_λ]Q ≥ 0 with ρ_λ = 2 mean Σ|u_i|²/λ_i and free weights λ_ik(x) > 0. Written with the potentials
U_ik = (8/9) c λ_ik r^(−2/3) ρ_λ it is a convex problem with one number F as its value: some weight works if F ≤ 1 and none if F > 1.
The program prints an upper bound of F (weights found) and a lower bound (from the dual problem, valid for every weight), both for the
discretised crystal. So a failure is not only a search that found nothing.

## Expectation, written before the first run on a crystal

- Helium and argon pass, since they already pass without weights.
- Diamond: fails with λ = 1 (the run without weights gave −0.343 Ry); with the best weights F near 1, more likely below than above.
- Silicon: F above 1, more likely than not.

For the global tests with layers (`layers.py`), also written before the first run on a crystal:

- The crude test Φ_x(t) ≥ c t^(4/3) fails for diamond and silicon; argon is doubtful.
- In the finer test the second-order condition (D), with the shares that are left for it, decides, and not the layer bounds (E) and (H).

## How to run

`sh experiments/lda_weighted/run.sh weights`, then `sh experiments/lda_weighted/run.sh rest`, from the top of the repository. Every result goes
to `results.json` under the name of the run. One thread per program. Most runs take seconds to a few minutes, the longest (20 and 30 Ry) about ten.

| program | what it does | section of the note |
|---|---|---|
| `weights.py NAME ECUT M STEPS` | (D) for three simple weights and the best weight, with a dual bound | 15 |
| `plain.py gaps` / `plain.py response` | Theorems 1 and 2 without weights; second variation | 15 |
| `pairs.py` | weights that work between every two k-points of the grid (larger periods) | 15 |
| `layers.py` | the global condition of Theorem 7 | 15 |
| `radius.py` | explicit n₀ of Theorem 5 | 15 |
| `layer.py` | random test of Lemma 6; largest violation 3.6e-14 | 13 |
| `counterexample.py` | made-up crystal with a gap, local condition satisfied, lower state elsewhere; sign in exact rational arithmetic | 14 |

Tests that can fail: `tests/test_lda_weighted.py` (scalar inequalities, layers, sign of the counterexample).

## Results

All numbers are in the tables of section 15 of the note. In short, the largest value over our runs, rounded up (cutoffs in Ry in brackets; meshes 4³ and 6³).
"Fails" means: at the parameters tried.

| | helium | argon | diamond | silicon |
|---|---|---|---|---|
| local, no weights (Theorem 2) | holds (20, 30) | holds (15, 20) | fails (15, 25) | fails (10, 16) |
| local, best weight found, same period: F at most | 0.257 (20, 30) | 0.386 (15, 20) | 0.549 (15, 25) | 0.742 (10, 16) |
| local, weights between all pairs of k, 4³: F at most | 0.324 (20) | 0.418 (15) | 0.787 (15, 25) | 1.346 (10), undecided |
| global, no weights (Theorem 1) | fails (20, 30) | fails (15, 20) | fails (15, 25) | fails (10, 16) |
| global, layers (Theorem 7) | holds at 20, just fails at 30 | fails (15, 20) | fails (15) | fails (10) |

F < 1 means that the condition holds on that grid. The layer scan covers a finite list of pairs of levels at k = 8/9, 1, 1.2,
1.6, 2 for helium 20 Ry (4x4x4), argon 15 Ry (4x4x4), diamond and silicon, and at k = 8/9 alone in the four other runs; what lies between is not
excluded. The shares are not monotone in k: for diamond and silicon the least h rises from k = 8/9 to 1. The local rows say that P is a minimiser among states *near* P, with a very small radius (3e-6 pairs
per cell for diamond). They are not a bound of the ground-state energy.

**Against the expectation.** Helium, argon and diamond came out as expected for the local condition. Silicon did not: we expected F above 1, and we
found weights with F between 0.70 and 0.75. For the layers, the crude test fails for diamond and silicon as expected, and argon passes it narrowly. The second expectation is half
right: (D) decides for helium and argon, but for diamond and silicon the layer bounds (E) and (H) already ask for more than the whole gap.

## Versions

Python 3.12.15, numpy 2.5.5, scipy 1.18.1, on 2 January 2027. SHA-256 of the programs that gave `results.json`:

```
713e524c27ebcc7dcddfa8dec17bc9f9ad9764f1d51f3101e73f18494912dcae  counterexample.py
eb171c7f2f0a576fd4011b3edf1ff0155b146979595d6480101452da59168c72  layer.py
9cade14c501b71a7372edbf3f9c4bafce27b631fd0ceb41964bb9e398e05c8d9  layers.py
2cfa0f98ca94b9cb841bfd0e9892c82b3769c4195ca8936926d06836bd891228  pairs.py
b5c0c2596d81679d11acb9ab47d486f2a66f95fc002ce4a496cb00cd6e60d425  plain.py
5550dd69d40fcbe997d14ce293d9339b2e687a94609df93aaaf4eabfcbab3e5e  radius.py
49552c2a378e56f36bdf28140347382e3d6d41573be43c8340a2f49dcdd6f54b  weights.py
```

`plain.py` was called `silicon.py` for the earlier silicon runs; the change was the crystal name as an argument. The two longest entries of
`results.json` for the layers were shortened after the run: for every k only the best pair of levels is kept, as `layers.py` now writes it.

## Sources

- **Silicon pseudopotential.** Entry `Si GTH-PADE-q4` of the CP2K file `data/GTH_POTENTIALS` (branch master, header "Last update
  02.04.2024"), https://raw.githubusercontent.com/cp2k/cp2k/master/data/GTH_POTENTIALS, read 2027-01-02. The C and Ar entries there agree with
  the numbers already used in this repository.
- **Silicon lattice constant.** 5.431020511 Å (22.5 °C, vacuum), CODATA 2022, https://physics.nist.gov/cgi-bin/cuu/Value?asil, read 2027-01-02.
- Diamond, argon, helium: `../gaproute_general/README.md`, `../rhfnonlocal/PLAN.md`.
