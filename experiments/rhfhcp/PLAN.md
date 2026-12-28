# Plan: hcp helium, (3)' at k = 0 and three k-points

Written before the checker of this directory was run on anything. The code was written, and float calculations were made to choose the
parameters; they are listed below. Primed equation numbers: notes/rhf-kgrid-3d.md; (6N), (8N): notes/rhf-block-kpoint.md.
Energies in Ry unless in units of u = 4π²/27.38 = 1.44187 Ry. Labels: [proven], [checked], [tested], [estimate].

## Operator

Ideal c/a, a² = 27.38, two atoms at ±(1/3, 2/3, 1/4), N = 2. |K|²/u = 4/3 (x² + xy + y²) + 3/8 z². With k = j/m, 12 | m and 12 | j,
t = m²|K|²/u = 6 (32 (p² + pq + q²) + 9 r²), (p, q, r) = (mG + j)/12, is an integer. Grid 41 × 41 × 24: m = 11808.

- W on |G|² ≤ 711 (32.0 bohr⁻¹). With 30 bohr⁻¹ the cut tail of V, which enters the width as 8τ (N = 2), would cost about 6e-5.
  Tail: direct sum up to |G|² = 1400, then the bound (2) of notes/rhf-local-psp.md with |S_G| ≤ 2.
- Density: `rho.json`, floats rounded to 2^-48, one number per orbit under the 24 symmetry operations. Self-consistent at 225 Ry on 8 × 8 × 5, then 4 damped
  steps at 699 Ry on the 6-grid. `estimate.py density` makes it; it uses only the wave lists and the symmetry of `kpoint.py`.
- What the hypotheses hang on is stated at each import in the note.

## (3)' at k = 0

Pairs (0.3, 1.17) and (0.7, 5.77). Restricting to two values of a costs 3e-6 of width on the same grid, by the estimator [estimate]
(9.446e-4 against 9.416e-4). One value more would not pay.

**Not the proof the estimate had in mind.** That was `positive` directly, with W_QQ ≥ −b_Q from the sum of |W_G| (35.5 Ry), and n ≈ 4500. In
floats it fails [tested]: a = 0.7 is short by 1.6 Ry at a cutoff of 110 Ry, a = 0.3 by 0.06 at 80. Instead:

1. Weighted Schur test on Q = {|K|² > E}: W_QQ ≥ −diag(r_K), r_K = Σ_{K' in Q} |W_{K−K'}| p_K'/p_K, any p > 0. So (1−a)|K|² + W ≥ α|K|² − β on Q.
2. (8N) with this: (1−a)|K|² + W + c'XXᵀ ≥ nu' in the full space, X the two lowest states. nu' lies between levels 2 and 3 of this operator.
3. Temple's inequality for the block: lowest level ≥ ρ₁ − ρ²/(nu' − ρ₁), ρ₁ the lowest Ritz value, ρ² the squared residual norm.

| a | E | F | nu' | c | p | α | float margin [tested] |
|---|---|---|---|---|---|---|---|
| 0.3 | 28 (40 Ry) | 312 (450 Ry) | −0.14 (−0.20 Ry) | 2 | \|K\|⁻³ | 0.07 | 0.48 |
| 0.7 | 42 (60 Ry) | 312 | −2.1 (−3.0 Ry) | 3 | \|K\|⁻² | 0.03 | 0.42 |

Expected: n about 870 and 1620, 33 000 far waves, a few CPU minutes, below 3 GB (the block checker needed 2.5 GB at n = 2229).
First a small size: a = 0.3 at E = 14, F = 100, to see time and memory. A refusal there says nothing about the real size.
If the real size is refused: one repetition with E half as large again, reported as such.

## The three k-points

nu = 0.625, U = −0.083, c = 2, E = 14 (20.2 Ry), F = 208 (300 Ry), trial vectors on |K|² ≤ 485 (699 Ry). All pairs are offered to both bounds.

| k | why |
|---|---|
| Γ | level 3 is lowest (0.6354) |
| (10/41, 10/41, 0) | nearest to (1/4, 1/4, 0), where level 2 is highest (−0.0837) |
| (13/41, 7/41, 5/24) | general |

Expected: width 2e-7 to 4e-7, margin of the count 0.009 at Γ, about 0.1 at the others, 24 CPU s each. If the count is refused at Γ: one repetition with E = 20.

The density of each k-point, which a full run needs, is computed for the time only.

## Criteria (fixed by the task)

1. (3)' is proven for both values of a, in at most 3 CPU h in all and below 6 GB.
2. All three k-points are proven: exactly 2 levels below the gap.
3. New central estimate, (3)' included, at most 20 CPU h with a width of at most 1e-3 Ry per cell. Between 20 and 100 h is reported separately.

Low, central, high of the new estimate: (smallest time, smallest width of (6N)), (mean, mean), (1.5 × largest time, largest width, c_w × 1.02 and 10 times the
mismatch of the densities). In all three: the proven b, nu = 0.625, top of the bands = U, the constants c_w of the screening, 8τ with the
proven τ, and |rho~ − rho| under the square, from the last damped step. Grid: as in the screening, the one with the fewest orbits. The width
of the 41 × 41 × 24 grid is given too, since (6N) and (8N) are tried on its points. The central width was 9.4e-4 without the last two terms.

Times: CPU seconds, one BLAS thread, load stated, no correction.

## Reference

- Our own floats at the same cutoff come from the code that makes the trial vectors, so they are not independent.
- DFTK at the same W (its coefficients are handed over, the kinetic energy and the lattice are DFTK's), at 700 and 900 Ry. The sums fall
  with the cutoff. Pass: the 900 Ry sum lies in the enclosure, and so does the 700 Ry sum less twice the change from 700 to 900.
- DFTK's own terms AtomicLocal and Hartree for our density against our W: largest difference of a coefficient. This tests structure factor, volume and pseudopotential.

## Controls

1. One occupied vector left out at Γ. Expected: refused, matrix not positive.
2. nu = level 3 + 0.002 at Γ. Expected: refused, matrix not positive.
3. b for a = 0.3 smaller than minus the float level by 1e-4, so false. Expected: refused, with the b that is proven.
4. (3)' with one of the two vectors left out. The second level (−1.153) is below nu'. Expected: refused.
5. nu' 0.03 above the third level of (3)'. Expected: refused.
6. rho at the first orbit with √3 in its structure factor increased by 1e-5; pairs with b + 1e-4, allowed because the operator changes by
   less than that. The enclosure at Γ must be proven and must miss the reference.
7. The same with 1e-6. No criterion: it shows where the comparison stops seeing.

## Budget

About 8 CPU h in all, at most 2 processes. Expected here: under 1 h after about 1 h of float work.

## Changes after the plan, 2026-12-28

1. **The small size was refused, so it did not show the growth.** a = 0.3 with E = 14, F = 100, and then E = 20, F = 200 (this second one not planned):
   "alpha |K|^2 - b - nu is not positive on Q", before any matrix. Seen before: float calculations only. We then ran the planned sizes unchanged,
   a = 0.3 first, and read the growth of time and memory off the two real sizes, n = 893 and 1653.
2. **The three k-points were timed a second time**, after the verdict was computed, to see the spread. The verdict uses the first times.
