# The energy half of diamond, joined with the gap half

The model is the electronic energy per primitive cell of diamond-structure carbon in the restricted Hartree-Fock functional **without exchange and
correlation**, with GTH-PADE pseudopotentials (q4), a = 3.566810 Å and all k of the Brillouin zone. **The number says nothing about real diamond.**

## Result

**9.77916447609320 ≤ E ≤ 9.77916549697901 Ry per primitive cell, width 1.021·10⁻⁶ Ry**, for the model without exchange and correlation stated above.
**This says nothing about real diamond.** Status: proved, under [what the interval rests on](#what-the-interval-rests-on). λ₅(H(k)) ≥ 2.2037 Ry for all k was proved in
the same run on 192 cells, for the density with digest db8b983e…; no part was read from disk. The run also gives λ₄(H(k)) ≤ 2.1184189 Ry, so the operator of the trial density has a gap of
at least 0.0852811 Ry above its fourth level. Record: [`record.json`](record.json), with the sha256 of the 16 program files and of the trial file.

    env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run python -u experiments/diamond_energy/join.py scratch-diamond/trial-23.xz \
        --nu 2.12 --degree 8 --steps 80 --state scratch-diamond/state --record experiments/diamond_energy/record.json

3406 s of CPU time (0.95 h, one thread) and 1.4 GiB, both halves together. This was the second run; the first was [refused](#the-setting-of-ν-was-changed-after-a-refusal).

| term of the width | expected before this run | found | inputs expected → found |
|---|---|---|---|
| residual, 2R/(δ(1 − ε)) | 1.40e-6 | 9.134e-7 | R 5.97e-8 → 3.890e-8; δ 0.0853 → 0.08528 |
| frame, 4 m̄ q/(1 − ε) | 1.0e-7 | 7.53e-8 | q 7.7e-9 → 5.716e-9; m̄ 3.27 → 3.288 |
| density, (a + 2 c_K q)²/2 | about 1e-10 | 1.18e-10 | |
| projectors, 16 e | 2.86e-8 | 2.863e-8 | |
| potential, 16 τ | 3.4e-9 | 3.44e-9 | |
| **width** | **1.53e-6** | **1.021e-6** | |

### The width is smaller than expected, and why

**1.02 µRy is just outside the range of 1.03 to 1.91 that we had set for agreement** (33 % below 1.53). We looked for the cause before using the result. It is the expected R and q that
were off, for two reasons. All numbers of this part are floats and not bounds.

- **Another X.** The claim holds for every symmetric polynomial X(k), and R depends on the choice. The program takes the Chebyshev coefficients of U*(H − ν)U up to degree 2m + 2 in each
  coordinate (m is the degree of the frame), rounded to doubles; it does not take the matrix itself ([why that matters](PROOFS.md#frame-x-and-polynomial-projectors-on-the-images)). The float study takes
  U*HU with energies counted from zero. As U is not exactly orthonormal (F = U*U − 1), a choice X = U*(H − c)U makes R larger than its least value by the mean of |F·U*(H − c)U|², up to a factor between
  1/(1 + ε) and 1/(1 − ε). That this is smaller with c = ν is what the numbers show for this frame, not a general rule. This accounts for 1.36·10⁻⁸ of the difference of 2.08·10⁻⁸ in R.
  Cutting and rounding X is far too small an effect to matter here (the reader's float estimate: coefficients of about 5·10⁻¹² in sum).
- **Too few Gauss points in the study.** With 8, 10 and the converged number of points per axis, R with the X of the study is 5.39, 5.97 and 5.25·10⁻⁸; q is 5.93, 7.66 and
  5.716·10⁻⁹. We had taken the values at 10 points. This is the other 0.72·10⁻⁸, and all of the difference in q.

`residual_float.py` computes R again with the exact projectors and the plane-wave sums of `../diamond_float/`; it takes only the trial file from this folder. With 20 × 15 × 13 points in the span
of the columns and 13 × 10 × 9 outside it gives, with the X of the program:

| wedge | R in floats | R proved | q in floats | q proved |
|---|---|---|---|---|
| 0 | 4.1884e-8 | 4.1888e-8 | 5.494e-9 | 5.494e-9 |
| 1 | 3.7602e-8 | 3.7607e-8 | 4.989e-9 | 4.989e-9 |
| 2 | 3.6358e-8 | 3.6363e-8 | 7.140e-9 | 7.140e-9 |

The proved R is above the float value by about 1.0 to 1.5·10⁻⁴ of it. **These floats are not the residual of the certified frame.** `residual_float.py` takes the coefficients of the frame and the number of
columns from the trial file, but the columns themselves, the operator reduced to them and the part outside them from another object, in which the columns are not rounded. In the trial file they are
rounded to 2⁻³⁴. This is a likely source of the remainder. The [blind reader](#the-blind-reading-and-what-was-done) computed R on the stored frame, in floats and with their own program, and got 3.8901·10⁻⁸, the proved
value to all these digits. How the remainder divides between the rounding of the columns, the polynomial projectors, the rounding of X and the Gauss points is not proved.
The best X at each k would be (U*U)⁻¹U*HU, with R = 3.73·10⁻⁸, 4 % less. It need not be symmetric or polynomial, so the program could not take it as it is.

### Comparison with float energies

The float energies of exact and polynomial frames at the same density, 9.7791652, 9.77916520 and 9.77916541, lie inside the interval. Two rules for the integral over k differ by about
2·10⁻⁷, a fifth of its width; that is an observation and not an error bar. The self-consistent mesh energies 9.7791842 (10³) and 9.7791832 (5³ Gauss points) lie 1.9·10⁻⁵ above it, as written down before
the run. That fits a mesh that is too coarse, but we have not shown that this is the cause.
These float programs and the program here were written by the same people and share the crystal data, so agreement does not test the model.

## The fine run, not done

Trial file: K = 24 (17 933 waves), 140 columns, degrees 16-10-8, 11.6 MB, sha256 `0b5200ebccafd557614c723275954d5290572747d6f380a41e56213f10007d62`. It exists on our machine.

    sh experiments/diamond_energy/inputs.sh 24
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run python experiments/diamond_energy/make_trial.py experiments/diamond_gap/trial.xz \
        scratch-diamond/columns-c-24-24-g5-24-240-4.npz scratch-diamond/trial-24.xz --columns 140 --degrees 16-10-8
    env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run python -u experiments/diamond_energy/join.py scratch-diamond/trial-24.xz \
        --nu 2.12 --degree 9 --steps 80 --state scratch-diamond/state --record experiments/diamond_energy/record-fine.json

| term | input (R and q from `residual_float.py`) | expected, Ry per cell |
|---|---|---|
| residual | R = 3.46e-9 (0.23 in the span, 1.31 outside with \|G\| ≤ K, 1.91 beyond K, in 1e-9); δ = 0.0853 | 8.12e-8 |
| frame | q = 1.48e-10, m̄ = 3.29 as in the rehearsal | 1.9e-9 |
| projectors, d = 9 | e = 9.1015e-11, proved | 1.5e-9 |
| potential | τ = 2.1505e-10, proved | 3.4e-9 |
| **width** | | **8.8e-8** |

Density not in the table: 10⁻¹⁰ in the rehearsal. Points: 22 × 15 × 13 in the span and 9 × 7 × 6 outside. On the file of the rehearsal, 7 × 5 × 5 points outside give the value of 13 × 10 × 9
to 0.2 %. Time, from slices of this trial file: about 2.4 CPU h for the energy half at 40 steps of the grid, and a few minutes each for 80 steps and for the gap half; at least 1.8 GiB. Over half of R comes
from waves beyond K = 24. So we expect that a larger K would lower the width further, more than more columns or degrees would. This is read off one frame and not proved: with more columns the best frame changes, and
its part beyond K with it.

## Expectation, written before the rehearsal run

Settings: K = 23 bohr⁻¹ (15 665 waves), 110 columns, degrees 12-8-6, projectors of degree d = 8 on |G| ≤ 36 · 2π/a, β' = 2.2037, ν = 2.1175.

*Remark of 1 January 2027: the unit in this line is wrong. The program takes the projectors on |G| ≤ 36 bohr⁻¹, which is 60 375 vectors (`columns.py`; 2π/a is 0.932 bohr⁻¹). The run and the value of e below are for
36 bohr⁻¹.*

| term | from | expected, Ry per cell |
|---|---|---|
| residual, 2R/δ | R = 5.97e-8 (10 points per axis), δ = 0.0862 | 1.38e-6 |
| frame, 4 m̄ q | m̄ = 1.67, q = 7.7e-9 | 5.1e-8 |
| density, a²/2 | `../diamond_float/`, another trial file | about 1e-10 |
| projectors, 16 e | e = 1.7897e-9, proved | 2.86e-8 |
| potential, 16 τ | τ = 2.1506e-10, proved | 3.4e-9 |
| **width** | | **1.47e-6** |

R, q and m̄ are float estimates of `../diamond_float/README.md`, section 2. We take a width between 1.03 and 1.91 µRy (30 % either way) as agreement.

CPU time of one slice of each kind, with `timing.py` on the trial file of the rehearsal (one thread, machine in use by others):

| part | measured | whole run |
|---|---|---|
| potential, projectors, symmetry | 1.6 s | 1.6 s |
| inner products with the projectors | 53 s | 53 s |
| inner products of the columns | 30 s | 30 s |
| Chebyshev grid for M, 41 × 33 × 29 points on each of 3 wedges | 9.6 s for 957 points | 0.33 h |
| Gauss points, 40 × 27 × 23 on each of 3 wedges | 17.0 s for 621 points | 0.57 h |
| **energy half** | | **0.92 CPU h**, 1.4 GiB at the peak so far |

The gap half adds a few minutes. This is below the 3 CPU h at which we would have stopped.

*Remark of 1 January 2027: below, "the error of that value" and "because of their coarse k-points" say more than we know; see [the comparison](#comparison-with-float-energies).*

**Float energy to compare with: 9.779165 Ry**, from exact frames at the same density with 8 and 10 Gauss points per axis
(`../diamond_float/README.md`, section 1, and `results.json`, key `R`: 9.7791652 with K = 24 and 120 columns at 8 points; the polynomial frame with
the settings of this run gives 9.77916520 with 8 points and 9.77916541 with 10). The two last values differ by 2·10⁻⁷, which we take as the error
of that value from the integral over k; it is an observation on two rules and not a bound. The energies of the self-consistent runs are higher
because of their coarse k-points: 9.7805153 (6³ mesh), 9.7793145 (8³), 9.7791842 (10³) and 9.7791832 (5³ Gauss points), so the last two are about
1.9·10⁻⁵ too high, more than ten times the expected width, and should lie **outside** the interval. The cutoff matters much less: from 20 to
24 bohr⁻¹ the energy falls by 4·10⁻⁹.

### The setting of ν was changed after a refusal

The text above is as it was committed before the run. The first run, with ν = 2.1175 and 40 steps, was refused by the program after the gap half had passed:
`UNKNOWN: (H3): M_nu is not negative on wedge 0, mu = -0.0038430`. It printed no energy. The reason is an allowance that we had forgotten when we chose ν. The program
bounds the top eigenvalue of M on a grid of (steps + 1)³ points and adds (π/steps)²/8 · Σ|j|²‖C_j‖ for what may happen between them
([proof](../gaproute_bands/PROOFS.md#5-the-top-eigenvalue-between-the-points-of-the-grid)). From the saved grid values of this wedge, in floats: the largest value of M on the grid is −0.0000996,
which with ν is 2.1174, as in the float study (the largest value on a grid, for the trial frame, and not the top of the fourth band); the sum is 5.113 and the allowance 0.0039426. Together −0.0038430, the refused number.

Since μ enters δ, δ is β' − e − (the bound of the top) for every admissible ν, apart from ε: a higher ν costs next to nothing, and the allowance costs its own size. It falls with the square
of the steps: 0.00099 at 80. **The second run has ν = 2.12 and 80 steps**, with nothing else changed. Written before it started: δ = 0.0853 instead of 0.0862. The same
look at the grid shows that the program's m̄, a sum of norms of coefficients, is 3.27 and not the 1.67 of the float study. So we expect 1.40e-6 (residual) + 1.0e-7 (frame) + 2.86e-8 + 3.4e-9 =
**1.53e-6**. The range we accept stays 1.03 to 1.91 µRy.

## What is computed

E is the infimum of the electronic energy per cell (two atoms, 8 electrons) over all states with the period of the lattice, in the limit of the full zone. The G = 0
coefficients of the Hartree potential and of the local ionic potential are set to zero. Two finite constants are therefore **not** in E: the ion-ion (Ewald) energy, and
the G = 0 constant of the short-range part of the local pseudopotential ([PROOFS.md, The potential](PROOFS.md#the-potential)). The nonlocal part is complete.

The method is that of [argon](../gaproute_bands/README.md): a trial density s, whose operator H has four levels below ν and the fifth above β' at every k, and a trial
frame U(k) of four polynomial columns with a polynomial X(k), the cut and rounded U*(H − ν)U of [above](#the-width-is-smaller-than-expected-and-why). Then

    lower = B₀ − 2R/(δ(1 − ε)) − 2 m̄ q/(1 − ε) − 8τ − 8e,     upper = B₀ + 2 m̄ q/(1 − ε) + (a + 2 c_K q)²/2 + 8τ + 8e,     δ = β' − e − ν + μ/(1 + ε).

R is the mean of the squared residual |(H − ν)U − UX|² and q the mean of |U*U − 1|², both in the Frobenius norm. a is an upper bound of the distance, in the norm of the Hartree energy, between the trial density and
the density of U(2 − U*U)U*, which is not quite a projection; 2 c_K q covers the step from there to the orthogonal projection on the columns of U. e bounds the error of the polynomial projectors and τ that of the
rounded and cut potential. The numbers that enter the interval are enclosed in balls of python-flint or are exact fractions. Underneath are exact integers and rounded floats with a proved error bound. The guesses, the
eigenvalue solvers and what is printed for information only are plain floats, and the interval does not rest on them. What is different for diamond is in [PROOFS.md](PROOFS.md): the symmetry with
the signs of two atoms, the two columns of the projectors, and the join.

- **Symmetry.** An operation of the crystal multiplies the coefficient at G by a sign χ(G). The sign comes from the translation in the operation and not from an exchange of the two atoms: inversion exchanges them
  and has χ = 1, and some operations that do not exchange them have χ = −1. The program uses the same χ for v, for s, for the average of the
  density and, up to one more sign of the sine column, for the projectors. It tests this on the data of the run for each of the 48 operations and refuses otherwise.
- **Columns.** The amplitude with its √2 and the eighth turns is one ball for each residue of σ(m) mod 8, rounded once to a double. The error is in η, about 10⁻¹³, and so in e.
- **Rule for e.** e = ω(2‖Q‖ + ω) with ω = δ + η: 1.7896·10⁻⁹ Ry for d = 8 and 9.1015·10⁻¹¹ Ry for d = 9, with K_p = 36 bohr⁻¹ (60 375 rows).
- **β'.** `join.py` runs the gap check of `../diamond_gap/` on the same file in the same process and compares what the two halves hold. `energy.py` alone prints that β'
  is ASSUMED.

## What the interval rests on

- The statements on paper: Propositions 1 and 3 and Lemmas 6' and 7 of [the general note](../../notes/gap-route-general.md), Theorem 1, Theorem 2 and Lemma 1' of
  [the projector note](../../notes/gap-route-projectors-diamond.md), Lemmas D1 to D3 of [the symmetry note](../../notes/gap-route-diamond-symmetry.md), [PROOFS.md](PROOFS.md) here and
  [the argon proofs](../gaproute_bands/PROOFS.md). **PROOFS.md, these programs and this record have had [a blind reading](reading.md) by a model of another family
  ([below](#the-blind-reading-and-what-was-done)). No person outside the team has read them.**
  The gap half has had [a blind reading](../diamond_gap/reading.md), which confirms λ₅ ≥ 2.2037 by another computation and names no fault that reaches the energy half.
- binary64 arithmetic with rounding to nearest and gradual underflow, matrix products in numpy's BLAS that are sums of products, exact int64 arithmetic; python-flint, the interpreter
  and the machine. Eigenvalue routines of numpy and scipy only make guesses.
- That the three wedges and their 48 images cover the zone: [`wedges.py`](../gaproute/wedges.py), exact arithmetic.
- The form and the constants of the pseudopotential, which are the model. Sources: [`../diamond_gap`](../diamond_gap/README.md#sources).
- **If a run was continued, the parts read from the state directory.** They are trusted: no test relates them to the data. The interval is then conditional, and the output says so. It names the parts, and its last
  line begins with `PROVED, if the parts read from the state directory are right:` in place of `PROVED:`. Our record was made in one run that read no part.

## What it does not say

- **Nothing about real diamond.** There is no exchange and no correlation, the nuclei do not move and the volume is given. E is not a total energy: two constants are left out.
- The trial density is not shown to be self-consistent or nonnegative. The interval does not need it. The gap above the fourth level is that of the operator of the trial density;
  this does not establish the gap at a self-consistent minimizer.
- States with a larger period than the lattice are not considered.
- The record is our report of the run. The trial file is not in the repository (7 MB), so a reader has to make it again, and another machine can give other last digits and
  so another file. Such a file is certified only by a run of its own that ends with PROVED. We expect about the same width, but nothing bounds the change.

## Trial file

`inputs.sh` makes the float density and the columns with the programs of `../diamond_float/` (they are started through `floats.py`, which only moves their output folder).
`make_trial.py` then fits the frames and writes integers. All of it is search and not trusted.

    sh experiments/diamond_energy/inputs.sh 23
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run python experiments/diamond_energy/make_trial.py experiments/diamond_gap/trial.xz \
        scratch-diamond/columns-c-24-24-g5-23-240-4.npz scratch-diamond/trial-23.xz --columns 110 --degrees 12-8-6

| file | sha256 |
|---|---|
| `scratch-diamond/c-24-24-g5.npz` | `dc4a1a66b7a6b0a623dfc73e96aaffd08a684045af8fc897f3c9c0364f16717d` |
| `scratch-diamond/columns-c-24-24-g5-23-240-4.npz` | `38333affdc48fdb6cc5a3c437ca288c4b7cb0ef05fb5fd3bb97d4624e5b417ab` |
| `../diamond_gap/trial.xz` | `985ce3e1c31cb6953818f9ea8f7ea4280d3bc10d13de56546609d0ba586111a8` |
| `scratch-diamond/trial-23.xz` | `ed2b0ab71cb0aa73d1fd713cfe978f83e01fc5030a8b2a33fca08d632d4f2ca4` |

**The density is that of the gap half, integer by integer.** A density made again does not give the same integers: 368 of the 509 differ, by at most 144 units of 2⁻⁵⁶
(2·10⁻¹⁵), and the digest is another one. So `make_trial.py` takes the integers from `../diamond_gap/trial.xz`, and the digest is db8b983e… as there.

## Imported, copied, added

No file of `../gaproute/`, `../gaproute_bands/`, `../gaproute_projectors/`, `../diamond_gap/` or `../diamond_projectors/` was changed.

| | what | from |
|---|---|---|
| **imported** | crystal constants, ion, sign rule and its test, local part, its tail (D3), reader of the density | `diamond_gap/diamond_model.py` (the one source for both halves) |
| | the gap half: `run`, `verdict`, `limits` | `diamond_gap/diamond_gap.py`, and `gaproute_bands/gap_cells.py` for the mesh |
| | δ and ‖Q‖ of the projectors, for both atoms | `diamond_projectors/bounds.py` |
| | `Operator`, `frame_bounds`, `integrals`, `gauss_orders`, `Store`, `Potential`, `start_record` | `gaproute_bands/energy.py`, loaded as its own module with `columns.py` in the place of `taylor.py` |
| | monomials, 1-d Taylor coefficients, rounding tests | `gaproute_bands/taylor.py` |
| | inner products, convolution, frames, Coulomb factors, wedges; reader of the packed file, balls | `gaproute/core.py`, `gaproute/check.py` |
| **copied and unchanged** | `upward`, `watch`, `lookup` in `join.py`; `convolve` in `make_trial.py` | `gaproute_bands/join.py`, `make_argon.py` |
| **copied and changed** | `table`, `operator_error`, `overlaps`, `forms` in `columns.py` (two columns, h > 0) | `gaproute_bands/taylor.py` |
| | `potential`, `density_distance`, `Trial`, `read`, `check`, `run_key` in `energy.py` | `gaproute_bands/energy.py` |
| | the other functions of `join.py` with a name of the argon join, e.g. `same_density`, `same_operator`, `member`, `account`, `statement` | `gaproute_bands/join.py` |
| | `Reduced`, `frame`, `trial`, `small` in `make_trial.py` | `gaproute_bands/make_argon.py` |
| **added** | `operations`, `cosine`, `symmetry`, `mean_over_group`, `assumption`, `write_record` in `energy.py`; `amplitude` in `columns.py`; `cells_of` in `join.py`; `direct.py`, `timing.py`, `floats.py`, `residual_float.py` | |

Of the list ["For the next remake"](../gaproute_bands/README.md#for-the-next-remake-of-the-records) of argon, the copies take the printed width from the decimal ends, write ≤ and ≥ for
both operators, put the condition on parts read from disk first, name what `account` cannot find, say that the gap is not that of a self-consistent minimizer, add up B₀ from its parts
in the join, and write the record to a second file before renaming it, with exit code 3 if that fails. This protects the last write only: at its start a run replaces an earlier record by
the remark that the run did not end, so a run that is interrupted leaves that remark and not the earlier record.

## The blind reading, and what was done

[The reading](reading.md) was made on 1 January 2027 by gpt-6.3-astra, a model of another family, in a clean room with copies of the files. **Its numbers are floats and not bounds.**

- **Before it opened the files of this folder**, with the trial file, `core.py` and its own programs only, it computed the trial functional B(s) ≈ 9.77916545 Ry and expected E within about 10⁻⁶ of it. Our B₀ is
  9.7791654432.
- From the stored frame it got the variational energy 9.77916543761 Ry. It lies inside the interval, below our upper end as it should.
- R and q of the stored frame, by wedge:

| wedge | R, reader | R proved | q, reader | q proved |
|---|---|---|---|---|
| 0 | 4.1888162e-8 | 4.1888e-8 | 5.494144596e-9 | 5.494e-9 |
| 1 | 3.7606854e-8 | 3.7607e-8 | 4.988825628e-9 | 4.989e-9 |
| 2 | 3.6363126e-8 | 3.6363e-8 | 7.140411011e-9 | 7.140e-9 |
| mean | 3.8901412e-8 | 3.8901e-8 | 5.716216587e-9 | 5.716e-9 |

- It added up both ends again in exact fractions from the numbers of the record, and got the same interval.
- **What it did not do.** It ran none of our programs and none of our tests (python-flint, numpy and scipy were missing there). It did not do the gap half again. Six modules were not given to it: `gap.py`, `gap_cells.py`,
  `gap_floats.py`, `gap_lemma7.py` and `gap_model.py` of `../gaproute_bands/`, and `../gaproute_projectors/bounds.py`.

It found no error in the argument or in the interval. It found sentences that were wrong or said too much, and three errors that no test would have seen. We checked each finding ourselves, and all of them are right. The
interval, the record and the programs named in it are unchanged; what changed is text, three new tests and the names of some old ones.

| finding | answer |
|---|---|
| the cutoff of the projectors is 36 bohr⁻¹, not 36 · 2π/a | corrected; a dated remark at the text from before the run |
| section 3 of the proofs does not state its conditions | they are at its start now, with the trust in the state directory |
| X is not U*(H − ν)U but its cut and rounded coefficients; otherwise the degree for the Gauss points is wrong | corrected here and in the proofs |
| Lemma 2: the frame is not made orthonormal; a, q and R described loosely | the surrogate density is written out; a, q and R defined |
| χ comes from the translation; a change of s alone does not falsify Lemma 1 | corrected |
| `residual_float.py` does not compute the residual of the certified frame | said, as a likely source of the remainder; the split is not proved |
| "one atom" in the tests is half the weight, not one atom | said in the table below and in the tests |
| a sine column of zeros passes `energy.symmetry` | said; it is another error than a missing column |
| the partial sum does not catch every τ that lost its tail; 2⁻⁴⁴ is less than the table gives | corrected |
| "seen by `direct.py` only" sounds like a guarantee; its `main` uses code of ours | corrected |
| 2·10⁻⁷ is no error bar, "mesh error" is a guess, a grid maximum is not the top of a band, a larger K is an expectation | corrected |
| a new trial file, an interrupted run over an old record | corrected |
| c_K halved; the local part outside the sphere left out with several chunks; a zero in the sine column at degree 8: seen by no test | **three new tests**, in the table below |
| times, memory, the refused run, the 368 integers and the order in which the texts were written cannot be checked from the files | not repaired: they are our reports, and the proof does not use them |

The changes made after the reading have been read only by us.

**To change when the record is made again.** These sentences stand in files whose hashes are in the record, so they are left as they are. `join.py` prints that nobody outside the authors has read PROOFS.md, which was so at the
time of the run; the docstring of `account` says that there are the tests against `direct.py` for what it cannot find, which is no guarantee; and the text on writing the record says that a write that is cut off leaves what was
there, which holds for the last write only.

## Tests, and errors made on purpose

`tests/test_diamond_energy.py` (44 tests) and `tests/test_diamond_energy_join.py` (36 tests) take about 30 s and 21 s of CPU time and can run side by side. The small case has 51 waves. `direct.py`
computes its energy, R, q and density from complex exponentials at the two atoms and dense matrices. Its functions import only numpy and the standard library; its `main` takes the small trial from `make_trial.py` and compares
with `energy.py`. The program is compared with it at points of each wedge. At the images and with two other origins `direct.py` is compared with itself: one point in each wedge, all 48 operations on the first wedge and every
seventh on the two others.

| error | reported by |
|---|---|
| C₂ left out of the local part | test against `direct.py`; the join, (W): v is not the potential of the gap half; if left out of both halves, the join against the constants written there |
| half of the local part in v (the weight of one atom, not one atom: that would have an imaginary part) | test against `direct.py`; the join, (W). `energy.symmetry` lets it pass |
| half of h in the projectors (again the weight, not one atom) | test against `direct.py`; the join: the numbers h differ |
| sine column removed | `energy.symmetry` |
| sine column set to zero | test against `direct.py`; the join: other columns at k = W/2. `energy.symmetry` lets it pass |
| one sine coefficient of degree 8 set to zero | **only** the test of `columns.table` against Hermite polynomials in 200 bits, for a few coefficients of degree 7 and 8 |
| χ = 1 in the average of the density | the program, `mean_over_group`; with that test removed, test against `direct.py` |
| χ = 1 in the symmetry of the projectors | the program, `energy.symmetry` |
| e = 0 or τ = 0 | test against values from below by `direct.py`, in floats and not certified; the join, `account`, and for τ also (W). A positive e that is a little too small is seen by no test |
| c_K halved | **only** the test against an own sum over the shells |
| square of the local part outside the sphere of the frame left out, or only its first chunk taken, when there are several chunks | **only** the test with chunks of 16 vectors, against an own dense sum |
| another density in the gap half | the join, `same_density` |
| a factor 2 for spin lost or doubled | of our tests only the one against `direct.py`; the join does not see it |
| one Gauss point fewer | test: the ball of R is disjoint from the right one. The test says nothing about the energy and q, whose degrees are lower |

For an error in a formula that both halves take from `diamond_model.py`, only a comparison with `direct.py` or with another program could show it. That is no guarantee: the small case has few waves and low degrees. A changed
constant in both halves is found by the join, against the numbers written there.
