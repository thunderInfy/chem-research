# Floats for the local theorem with LDA exchange

Numbers behind [`notes/lda-certificate.md`](../../notes/lda-certificate.md). **Floats without error bounds, except `supercell_example.py` and
`cuberoot.py` (last section).** Three blind attacks: [`attack.md`](attack.md) on Theorems 1 to 3 and Lemma 1, and [`attack-2.md`](attack-2.md) on Lemma 2, Theorem 4, the supercell example and the density
bounds. The second found no fault in Theorem 4 and the example; Lemma 2 and the density bounds were repaired after it. The third,
[`attack-cuberoot.md`](attack-cuberoot.md), went at `cuberoot.py` and the bounds (6) and (7) of the note: no fault in the mathematics, faults in the output and the
input checks, repaired since. Everything runs on one thread. Run from the repository root, each with `nice -n 19 uv run experiments/lda_certificate/...`:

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

## The cube root of the density: `cuberoot.py`

Bounds for a trigonometric polynomial p near ρ̃^{1/3}, for any declared ρ̃: the non-polynomial terms of section 5 of the note. What decides is an integer, a
fraction or a ball; floats only propose p and a weight. The derivations and the conventions (mean-value coefficients, integrals over one cell, Hartree) are
in the docstring. This is one piece: it does not bound the residual of a frame, the Hartree or one-body energy, or any margin. The input is not shown to be the
density of a crystal.

| command | what it gives |
|---|---|
| `cuberoot_input.py lda OUT.json` | self-consistent density with exchange, floats rounded to 2^-60 (`density-he-fcc-lda-80.json`, 80 Ry, 2×2×2) |
| `cuberoot_input.py frame OUT.json` | ρ̃ of the frame `../gaproute/certificates/fcc.xz`, made without exchange, with an error bound; 12 min, 160 kB, not stored |
| `cuberoot.py DENSITY.json 24 -o RECORD.json` | the bounds for p cut at 24/bohr; 22 s, 0.6 GB |

Bound / float, p alone (ε = 0). Limit for r²: 1e-9 Ry².

| ρ̃, q (1/bohr) | p ≥ | min ρ̃ ≥ (bohr⁻³) | max abs(d̃) | r² (Ry²) | operator error (Ha) | exchange energy error (Ha) |
|---|---|---|---|---|---|---|
| LDA 80 Ry, 20 | 0.0636 / 0.0672 | 1.8e-4 / 3.0e-4 | 7.6e-5 / 7.4e-5 | 2.1e-10 / 1.6e-10 | 0.031 / 0.027 | 3.3e-10 / 3.7e-11 |
| LDA 80 Ry, 24 | 0.0636 / 0.0672 | 2.5e-4 / 3.0e-4 | 1.1e-5 / 4.3e-6 | 4.1e-12 / 3.9e-12 | 0.0043 / 0.0016 | 7.9e-12 / 9.4e-13 |
| LDA 80 Ry, 30 | 0.0636 / 0.0672 | 2.6e-4 / 3.0e-4 | 8.0e-7 / 2.9e-7 | 2.1e-14 / 2.1e-14 | 3.3e-4 / 1.1e-4 | 4.1e-14 / 5.4e-15 |
| frame, 24 | 0.1065 / 0.1111 | 9.5e-4 / 1.4e-3 | 2.6e-4 / 2.6e-4 | 8.6e-10 / 3.2e-10 | 0.037 / 0.034 | 8.4e-10 / 4.3e-11 |
| frame, 30 | 0.1065 / 0.1111 | 1.2e-3 / 1.4e-3 | 1.0e-5 / 1.0e-5 | 6.8e-11 / 3.7e-13 | 0.0015 / 0.0013 | 8.0e-11 / 5.0e-14 |

- At q = 16 the 80 Ry density is refused: r² 4.0e-9 Ry². Records: `cuberoot-he-fcc.json` (LDA, 24), `cuberoot-he-fcc-frame-q24.json`, `cuberoot-he-fcc-frame-q30.json`.
- **The 80 Ry density is too smooth a test.** It has no waves beyond 17.9/bohr; the frame's density reaches 73.9. At q = 24 the frame leaves 80 times more in
  r² (float). A frame made with exchange will have such a tail too, so plan with q = 30.
- For the frame, the gap between bound and float at q = 30 comes from the error bound of the input, 1.8e-7 bohr⁻³ at every point.
- With ε (LDA density, q = 24), residual / operator / exchange energy in Ha: ε = 1e-3: 1.2e-5 / 0.0050 / 2.4e-6; 1e-4: 1.1e-6 / 0.0043 / 2.4e-8;
  1e-5: 1.0e-6 / 0.0043 / 2.5e-10. The exchange energy here is that of exchange alone and contains the linear term (8/3)c·max p·Nε². **In (7) only the squared
  term c∫(abs(d̃)+ε²ρ)²/(3p²) may be used**; the frame term of (7) already holds the linear one, which would be counted twice. The squared term has its own
  column and the entry `energy_square`: 1.2e-11 / 7.9e-12 / 7.9e-12 Ha for the three ε. For ω² ≤ 1e-7 Ry² these terms alone allow ε ≤ 0.0038; if they may use 1/6 of ω, ε ≤ 0.0015; 1/10, ε ≤ 0.0011. These are the
  largest of the finite set j·10^-(k+1), 10 ≤ j ≤ 99, 1 ≤ k ≤ 6, below 1/2; `null` in a record means that none of this set is small enough, not that no ε is.
- Bounds in the records are text, rounded in the safe direction. Read them with `Fraction` or `Decimal`: as a binary64 number a bound can end up on the
  wrong side. `sup_error` and `frame_defect` are exact. The numbers under `float` are JSON numbers and prove nothing.
- Min ρ̃ is also a lower bound of ρ, as ρ ≥ ρ̃.
