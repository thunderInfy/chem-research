# Floats for the local theorem with LDA exchange

Numbers behind [`notes/lda-certificate.md`](../../notes/lda-certificate.md). **Floats without error bounds, except `supercell_example.py`.** Two blind attacks on the
note: [`attack.md`](attack.md) on Theorems 1 to 3 and Lemma 1, and [`attack-2.md`](attack-2.md) on Lemma 2, Theorem 4, the supercell example and the density
bounds. The second found no fault in Theorem 4 and the example; Lemma 2 and the density bounds were repaired after it. Everything runs on one thread. Run from the repository root, each with `nice -n 19 uv run experiments/lda_certificate/...`:

| command | what it gives |
|---|---|
| `residual.py he-fcc 2 250 20 40 60 80 110` | density with exchange, margin, M, residual r², largest allowed r; writes `results.json`, densities in `cache/` |
| `residual.py ar 2 120 15 25 40 60` | the same for argon (the 60 Ry run takes 90 s) |
| `tail.py he-fcc 2 80 28 30 32` | r² from waves with norm of G above 28, 30, 32, at one k |
| `fields.py ar 2 60 19 21` | Fourier tail of the density and of its cube root; error of cutting the cube root |
| `conditions.py` | the conditions of Theorems 1 to 3, with the constants in `results.json` |
| `range.py he-fcc 2 40`, `range.py ar 2 25` | cost of Lemma 1: from level N+1 to the range of Q; needs the density from `residual.py` |
| `trial.py 150 1`, `trial.py 150 2` | random test of inequality (3) and of the bound on √ρ |
| `supercell_example.py` | the constants of the supercell example (section 4 of the note), in exact fractions with bounds for π; tested by `tests/test_lda_certificate.py` |

Units: Ry and Ry² in tables and printed lines, Hartree inside the block `hartree` of `results.json` (r² in Ry² is 4 times r² in Ha²).

**Results** (2 January 2027)

- `conditions.py`: largest ω² in Ry² for Theorem 1 / 2 / 3: helium 6.3e-6 / 5.0e-6 / 3.2e-7, argon 3.2e-8 / 3.2e-8 / 2.5e-9. It assumes
  sup‖QHP‖ = 10ω and that −PJP is at most 1 Ha. Both are guesses.
- `range.py`, margin in Ry with level N+1 / on the range of Q / left by Lemma 1: helium 0.9235 / 0.8783 / 0.8555, argon 0.2973 / 0.2831 / 0.2528.
- `trial.py`: 300 random crystals with five states each, two seeds. Inequality (3) was never violated; the smallest left − right was 0.0018 ω²/b, and up to
  88% of the allowed energy drop was reached. The bound on √ρ held up to rounding (−2e-12).

**Limits.** The k-mesh is 2×2×2; M is a maximum over k and moved between 4.0 and 7.4 for helium (4.0 is the 4×4×4 run at 20 Ry). `tail.py` looks at one
k-point. The pseudopotentials and lattices are those of `experiments/lda_modified_gap/`; no other data are used.
