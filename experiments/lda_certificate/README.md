# Floats for the local theorem with LDA exchange

Numbers behind [`notes/lda-certificate.md`](../../notes/lda-certificate.md). **Floats without error bounds, except `supercell_example.py`,
`cuberoot.py`, `margin.py` with `level.py`, and `residual_bound.py` (own sections below).** Four blind attacks: [`attack.md`](attack.md) on Theorems 1 to 3 and Lemma 1, and [`attack-2.md`](attack-2.md) on Lemma 2, Theorem 4, the supercell example and the density
bounds. The second found no fault in Theorem 4 and the example; Lemma 2 and the density bounds were repaired after it. The third,
[`attack-cuberoot.md`](attack-cuberoot.md), went at `cuberoot.py` and the bounds (6) and (7) of the note: no fault in the mathematics, faults in the output and the
input checks, repaired since. The fourth, [`attack-margin.md`](attack-margin.md), went at `margin.py` and `level.py`: the numbers hold, but there were two ways to get a
false record out of the program. They are closed, see [`answer-margin.md`](answer-margin.md). Everything runs on one thread. Run from the repository root, each with `nice -n 19 uv run experiments/lda_certificate/...`:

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

## A trial frame with exchange: `frame_make.py`

`fcc-exchange.xz` (1.0 MB) is a frame for fcc helium with LDA exchange, in the unchanged format of `../gaproute/check.py`. **It is a hint. All numbers of
this section are floats, except the bounds quoted from `cuberoot.py` and `cuberoot_input.py`; nothing is proved about the crystal.** The theorem of
`../gaproute/check.py` is about H without exchange, so its interval must not be quoted for this file. The frame has |G| < 31/bohr (51109 waves), 32 columns
and degrees 7, 6, 4 in k, fitted to H of the self-consistent density on the 8×8×8 mesh.

| command | what it gives |
|---|---|
| `frame_make.py scf 31 8` | self-consistent density, kept in `cache/`; 50 s |
| `frame_make.py make 31 8 32 7 6 4 OUT.xz` | the frame; 30 s after `scf` |
| `frame_make.py measure FRAME.xz 37 8 --orders 10 9 8` | the table below, at Gauss points that the fit did not use |
| `frame_make.py scan 37 4` | waves, columns and degrees, each part alone; 6 min |
| `frame_make.py input FRAME.xz OUT.json` | input for `cuberoot.py`; 3 min |
| `frame_compare.py 40 2` | against `../lda_modified_gap/study.py`: same crystal and potential, energies 7e-9 Ry apart, levels 1e-8 Ry |

| mean over the zone | value | target |
|---|---|---|
| ω² (Lemma 2), Ry² | 1.9e-8 (1.83, 2.01, 1.93e-8 with 240, 630, 2160 points) | 1e-7, better 3e-8 |
| its part inside / outside the 51109 waves | 8.8e-9 / 1.04e-8 | |
| r² without weight, Ry²; inside / outside | 2.11e-7; 4.8e-9 / 2.07e-7 | |
| ½∫ρX² of the cube root, Ry² | 6.6e-14 | |
| ε, largest value found | 3.5e-5 (`cuberoot_input.py` bounds it by 5.6e-5) | 1e-3 |
| q | 2.2e-10 | 1e-9 |
| E(P) − self-consistent energy (37/bohr, 8×8×8), Ry | 1.0e-8, 1.6e-9 with 630, 2160 points | |
| largest density difference on the grid, bohr⁻³ | 2.5e-5 | |

- **Waves and columns dominate, about equally.** Alone (weighted, Ry²): waves 2.0e-8 at 30/bohr, 2.5e-9 at 32; columns 1.7e-8 with 28, 5.4e-9 with 32,
  9.5e-10 with 36; degrees 7, 6, 4 at most 6e-10. Degrees 6, 5, 4 would do for ω² (7.8e-9) but give q = 3.8e-9. Self-consistency: 6e-15, for free.
- A second cutoff and mesh: radius 29 gives ω² 7.8e-8; the density of the 4×4×4 mesh 2.0e-8. The self-consistent energy moves by 1.3e-6 Ry from mesh 4
  to 6, by 8e-10 from 6 to 8, and by 4e-10 from 31 to 37/bohr.
- `cuberoot.py` at q = 30 (bound / float): p ≥ 0.0655 / 0.0708, ρ̃ ≥ 2.7e-4 / 3.5e-4, r² 2.7e-11 / 6.0e-13 Ry², operator error 0.0048 / 0.0041 Ha,
  exchange energy error 5.1e-11 / 9.4e-14 Ha. Record: `cuberoot-he-fcc-exchange-q30.json`.
- The weight of Lemma 2 uses the margin 0.886 Ry of the 80 Ry float run in `results.json`, and a minimum of V + V_H − (20/9)c·p on a grid. Neither is a
  bound. |G+k|² is replaced by a lower bound over the zone. Record: `frame-he-fcc-exchange.json`. Test: `tests/test_lda_frame.py`.

## Condition (1) for this frame: `margin.py`

`margin.py` proves condition (1) of the note for the operators made from `fcc-exchange.xz`: at every k and in the infinite basis, QJQ ≥ κ on Ran Q,
P(ν−H)P ≥ κ_P on Ran P, and J ≥ T−β. P is the projection on the range of the frame, and ρ in H and J is the density of P. **It is one of the
conditions of the theorem. Conditions (2) to (4) are not touched, and nothing here is about the ground state.**

    nice -n 10 uv run experiments/lda_certificate/margin.py experiments/lda_certificate/fcc-exchange.xz -o RECORD.json

About 11 CPU minutes and 1.3 GiB on one thread: 5 minutes for the proof, the rest for the floats beside it. Record: `margin-he-fcc-exchange.json`.

| Ry | proved | float |
|---|---|---|
| ν (chosen) | −0.738168 | |
| κ | ≥ 0.593815 | 0.73494 |
| κ_P | ≥ 0.148453 | 0.15369 |
| κ+κ_P, does not depend on ν | ≥ 0.742269 | 0.88863 |
| β | ≤ 31.6226 | 31.1318 |
| level 2 of T + v_J, v_J without mean | ≥ 0.56 | 0.655 |
| sup of ‖QJP‖ | ≤ 0.396118 | 0.39537 |

The floats are dense matrices of 3143 waves at 18 points k, with P from the lowest vector of H and not from the frame; they share only the input with the
proof. `results.json` has 0.886 Ry for the margin from `residual.py` at 80 Ry. All numbers of the record are decimals rounded in the safe direction.

- **The proved margin is 0.146 Ry below the float one.** Most of it, 0.095 Ry, is the distance of L = 0.56 from the float level 2. Lemma 1 takes 0.096 Ry from L where the floats
  lose 0.059, so 0.037 more. The step from (ρ̃, p) to (ρ, ρ^{1/3}) costs 0.0096 Ry in κ and again in κ_P. L is limited by the mesh: between its points Lemma 7 loses 0.34, 0.085 and 0.038 Ry with mesh 1, 2 and 3. Mesh 3 is used (81 cells, 324 vertices).
- The float column has a basis error of some mRy: its top of PHP, −0.89186 Ry, falls to −0.89620, −0.89647 and −0.89648 with 6975, 13635 and 30155 waves. The
  proved bound for the same operator is −0.89622, and −0.88662 with the step to ρ.
- **No part is conditional.** ‖QJP‖² = N/S−(M/S)² with S = U\*U, M = ⟨U, AU⟩, N = |AU|², A = T+v_J, and SN−M² is a polynomial in k. So the supremum over k is
  proved on the frame, and no residual program is needed. The frame is read once, and the density is made from what was read.
  There is no option to bring a density.
- **What it rests on:** Lemma 1 and section 5 of the note, Lemma 7 of [`gap-route-general.md`](../../notes/gap-route-general.md), the programs whose hashes are in the record,
  and python-flint. Level 2 alone rests on binary64 matrices with proved error radii too, so on (A1) to (A5) at the top of `../gaproute_bands/gap_floats.py`.
- `../gaproute_bands/gap.py` was not changed. `level.py` imports its modules and has its own blocks, with one vector T for each cell. One fixed T for all cells, as
  in `../gaproute/check.py`, loses about 0.35 Ry with this deep potential.

**How to divide the margin.** ν is free, and the default gives κ 4/5 of the margin, up to the rounding of ν to six places. The table is what the theorem of `conditions.py` would then
allow, *in floats*, with the proved margin 0.742 and β. It shows the largest ω² in 1e-8 Ry² for three of its conditions:

| κ / margin | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|---|
| trap | 1.4 | 6.3 | 20 | 45 | 100 | 200 | 280 |
| gap | 1.4 | 6.3 | 20 | 45 | 100 | 160 | 220 |
| uniqueness | 0.32 | 1.0 | 2.5 | 5.0 | 7.1 | 10 | 11 |

The ω² of the frame is at most 2.15 with the κ and β of this record (next section). A larger κ makes ω² larger through the weight, but helps every condition more. At ω² = 2e-8 Ry² the smallest width of the
energy is 7.3e-8 Ry with 4/5 and 1.31e-7 with 1/2. From 0.8 to 0.9 little is gained and κ_P is halved. The ω² of 1.9e-8 Ry² in the section on the frame is a float, weighted with the float margin.
The bound in the next section is weighted with the proved one.

**An independent calculation.** The attack wrote its own program in floats and found the lowest levels of H and J at two points k, with up to 2.85 million waves. All its values are on the
safe side of the bounds here: level 2 of J is 0.874 and 1.029 Ry against ≥ 0.689, ‖QJP‖ is 0.377 and 0.370 against ≤ 0.406. This is a numerical check at two points, and no proof.

`tests/test_lda_margin.py` runs the steps on a small frame against floats, with planted faults: p times 1.01, the 8/9 left out, one wave missing, ν too high, a
cell skipped, the file replaced during the run, the factor 4/3 in J, a wrong sum of |v_G|. The small frame gets its level 2 from a stub, and the level step is tested alone on coarse cells, so **only the full run tests the two together**.

## Bounds for ω, E(P) and ‖QHP‖ with exchange: `residual_bound.py`

For fcc helium with LDA exchange and a stored frame, in ball arithmetic, for the whole zone and the infinite basis. Here P is the **trial projector**, the projection
on the range of the frame, and H, ω and E(P) are made from P and its own density.

**The full frame `fcc-exchange.xz`** (51109 waves, 32 columns, p with q = 30, 611767 rows):

| for the trial projector P | proved | |
|---|---|---|
| ω², Ry² | ≤ 2.1432e-8 | (6), with the proved κ ≥ 0.593815 and β ≤ 31.6226 Ry of `margin-he-fcc-exchange.json`, s = 0.0118. Float with the float margin: 1.9e-8 |
| ω, Ry | ≤ 1.4640e-4 | |
| its first term, the weighted residual, Ry | ≤ 1.4056e-4 | **dominates**: 96% of ω |
| its second term, p against ρ^(1/3) and the two Hartree parts, Ry | ≤ 5.84e-6 | |
| E(P) per primitive cell, Ry | [−2.966485047169, −2.966485046052] | (7); width 1.12e-9 Ry. Without the energies named under "G = 0" below |
| mean of Σ_G abs(R_G)², no weight, Ry² | ≤ 2.1146e-7 | float 2.11e-7 |
| sup over k of ‖QHP‖, Ry | ≤ 0.012685 | 0.0096 of it is the crude bound of p against ρ^(1/3) in the operator norm |
| ε; what v leaves out, τ, Ry | ≤ 5.5945e-5; ≤ 1.85e-11 | |

- **Nothing is certified yet about the ground state.** These are bounds for one trial state. Of the theorem, condition (1) is proved for it (`margin.py`) and ω is bounded;
  ζ, j, M, R, n₀ and the joining argument are open.
- Of the width of E(P), 9.4e-10 Ry is the distance of the frame from a projector (2m̄q/(1−ε) at each end), 1.0e-10 the exchange remainder and 7.4e-11 the potential.
- 5 CPU minutes and 1.3 GiB on one thread. Records: `residual-he-fcc-exchange-q30.json` (`prove`) and `omega-he-fcc-exchange.json` (`omega` with both records):

      nice -n 10 uv run experiments/lda_certificate/residual_bound.py prove experiments/lda_certificate/fcc-exchange.xz experiments/lda_certificate/fcc-exchange-p30.json --record RECORD.json
      uv run experiments/lda_certificate/residual_bound.py omega RECORD.json --margin experiments/lda_certificate/margin-he-fcc-exchange.json --record OMEGA.json

| what | step of the note | conditional? |
|---|---|---|
| upper bound of ω | (6), Lemma 2 | yes: on condition (1) with the κ and β that are given. This program does not prove them; `margin.py` does for the full frame |
| interval for E(P) | (7) | no |
| upper bound of ‖Q_k H_k P_k‖ at every k | triangle inequality, Legendre coefficients of R | no |

| command (`P.json` is the polynomial p) | what it gives |
|---|---|
| `residual_bound.py propose FRAME P.json --q 30` | p from floats, one integer per star. A hint; for `fcc-exchange.xz` it is stored as `fcc-exchange-p30.json` |
| `residual_bound.py prove FRAME P.json --record OUT.json` | the bounds; with `--kappa-ha K --beta-ha B` also ω |
| `residual_bound.py omega OUT.json --margin MARGIN.json [--record OMEGA.json]` | ω from a record, with κ and β read from a record of `margin.py`. The program converts Ry to Ha, and refuses a record of another frame, one that is conditional and one that does not say that its numbers are proved. It computes none of the numbers in the two records again, and OMEGA.json says so |
| `residual_bound.py omega OUT.json --kappa-ha K --beta-ha B [--s S]` | ω from a record, for any κ, β, s **in Hartree**; no new run, 0.1 s |
| `residual_bound.py time FRAME P.json` | measures a few slices and extrapolates; proves nothing |

Exit codes: 0 the bounds were printed, 1 NOT PROVED or a crash, 2 wrong usage or a missing file.

**How.** The derivation is at the top of the program.

- *First term of (6).* R_p = H_p U − UΛ with the exact polynomial p. Row G of R_p is six columns of integers times polynomials in k. The rows are all G where
  U or V·U has an entry, which the program tests, so nothing is left outside. The mean over the zone is a Gauss sum, and the program tests its degree against that of |R|² times
  the Jacobian. A second sum of |R|², over inner products of `../gaproute_bands/energy.py`, has to overlap the first.
- *Second term of (6).* ½∫ρX² from `cuberoot.py`, with its ε² and Hartree parts, and the Hartree potential of ρ̃ − s, s the trial density.
- *(7).* The exchange remainder enters once, at the lower end, as c∫(abs(d̃)+ε²ρ)²/(3p²). The linear term (8/3)c·max p·q is not added. The Hartree remainder enters at
  the upper end.
- *G = 0.* p has a mean, so −(4/3)c·p₀ stays in the operator: it is moved into the level, and B uses the level with it. The exchange energy is complete. **E leaves out** the
  ion-ion (Ewald) energy and the finite G = 0 constant of the local pseudopotential; the G = 0 coefficient of the Hartree potential is set to zero.
- *Other κ, β, s.* The record holds the mean of Σ|R_G|² per group of whole shells, with a proved lower bound of |G+k|² in the group. κ, β and s do not occur in these numbers.
  1/D falls as |G+k|² grows, so 1/D at the lowest value times the sum is an upper bound for every allowed choice.
- *Units.* Ry; names ending in `_Ha` are Hartree. Bounds are text, rounded in the safe direction: read them with `Fraction` or `Decimal`.

**Small frame of the test** (181 waves, 6 columns, degrees 3, 3, 2, p with q = 14, 32743 rows; κ = 1/10 Ha and β = 7/10 Ha are made up). It is a bad trial state on purpose, so that
every remainder can be seen. The floats use FFTs, more Gauss points and a larger box, and no inner products of the program.

| | bound | float |
|---|---|---|
| mean of Σ_G abs(R_G)², Ry² | 7.77989 (both ways) | 7.77989 |
| first term of (6), Ry | 0.6664 | 0.5657; 0.6642 with the minimum of abs(G+k)² over the zone |
| second term of (6), Ry | 0.6060 | 0.2652 |
| ω, Ry | 1.2725 | |
| E(P), Ry | [−2.51136, −2.40092] | −2.439317 |
| B plus the Hartree remainder 0.033647, Ry | −2.439316 | −2.439317 |
| sup‖R_p‖, Ry | 3.453 | 2.864 (375 points) |
| sup‖QHP‖, Ry | 4.934 | |

- The width of the E(P) interval here is the cut of the ionic potential (0.0768 Ry) and the Hartree remainder (0.0336 Ry). The first comes from the short
  reach of the potential here (22/bohr), the second from a trial density made at k = 0 only.
- With p = 0 the program gives the same B, R, q, a, m̄ and τ as `../gaproute_bands/energy.py` on a frame without exchange.
- Refused: one Gauss point fewer, a dropped row, p times 1.01, p without one star, a frame without one wave. Moves the E(P) interval off the float: a wrong exchange
  factor, the exchange constant dropped, p left out of E.
- **The second sum of |R|² cannot show that the Gauss rule is exact.** One point fewer changed the sum by 2e-19 of its value on a small frame, far below the radius 1e-15 of the
  comparison. Only the test of the degree shows it. The comparison does find a dropped row.
- The bound for p against the cube root in the operator norm is crude: max abs(d̃)/min p², about 1000 times the float on this frame.

Tests: `tests/test_lda_residual.py` (small frame) and `tests/test_lda_omega.py`, which computes ω of the full frame again in floats from the two records, all in Ry, and fails when a factor 2 is
planted in κ, in β, in both or in the second term. It also has the records that `omega` must refuse.
