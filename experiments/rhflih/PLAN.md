# Plan: is a certificate for LiH with two occupied bands affordable?

Written and committed before we computed any number of LiH. Later changes are added at the end, dated, with what we had seen by then.

**Question.** Go or no-go for a certified reduced Hartree-Fock energy per cell of rocksalt LiH, k-grid error included, by the method used for helium
(`notes/rhf-local-psp.md`, `notes/rhf-kgrid-3d.md`; a prime marks equations of the second). Float estimates only: no proof, no certificate.

## Limits, fixed

- **go**: some m gives an estimated width <= 1e-3 Ry per cell at <= 20 CPU h for the check;
- **no-go** otherwise. Between 20 and 100 CPU h is still no-go, but we say so separately ("reachable with a better strip bound").

The verdict is that of the central estimate. If the low or the high estimate falls on the other side, we say so next to it.

## Model

Rocksalt, fcc, a = 7.72 bohr, H at the origin, Li at (a/2)(1, 1, 1), two pairs per cell (N = 2), 48 operations, V_0 = 0, no exchange or correlation.

- a: 4.0856 angstrom at room temperature, Smith and Leider, J. Appl. Crystallogr. 1 (1968) 246, that is 7.7207 bohr. We read the value in table 1 of
  Barrera et al., Chem. Phys. 317 (2005) 119, which also lists 4.084, 4.0752 and 4.0835; we did not read the original.
- Pseudopotentials: CP2K `data/GTH_POTENTIALS`, branch master, read 2026-12-28 (file header: last update 02.04.2024).
  H GTH-PADE-q1: r_loc 0.2, C1 -4.18023680, C2 0.72507482. Li GTH-PADE-q3: r_loc 0.4, C1 -14.03486849, C2 9.55347627, C3 -1.76648817,
  C4 0.08436998. Both entries have 0 projectors. Table I of Hartwigsen, Goedecker and Hutter (1998), read in arXiv:cond-mat/9803286v1, has the same digits rounded
  to six places for H and "Li sc" (Z = 3), and no projector parameters. So the method covers both. (Li with Z = 1 has projectors; we do not use it.)

## How each input is computed, and what would make us distrust it

| input | how | distrust it if |
|---|---|---|
| V_G | formula (5) of the 1998 paper, with C3 and C4 | it differs from numerical integration of the real-space form by more than 1e-8 |
| ground state | DFTK 0.8.2: 4^3 grid at rising Ecut; 2^3, 4^3, 8^3 (12^3 if cheap) at one Ecut. Gamma, X and L are in every even grid, W = (1, 1/2, 0) only if 4 divides m | the last step in Ecut or m moves the gap by more than 0.005 Ry |
| the same, own code | 4^3 grid, 200 Ry | **tolerance**: energy 1e-4 Ry per cell, each compared level 5e-4 Ry. If they differ by more, we find out why before going on |
| gap, mu, g | top of band 2 and bottom of band 3 over the finest grid and the four points; nu = bottom of band 3 minus 0.01 Ry (helium had 0.0104) | the extrema are not at or next to a grid point |
| b(a) of (3)' | minus the lowest level of (1-a) D_0^2 + W at k = 0, at rising Ecut, for a from 0.05 to 0.95, raised by 1% | the same code does not give helium's `A_B`, or the last step in Ecut changes b by more than 1% |
| c_w | lattice sum at k = 0. It bounds the operator w, not the states, so N does not enter | helium's table does not come back |
| strip, A, B, alpha | (5)', (7)', (8)', (9)' from `../rhf1k/estimate3d.py`, with N = 2 in A and B; e in (9)' is the sum over both bands | |
| width | (11)': 4A + (alpha + 2B)^2/2 + 2<u-l>. The cut tail of V (4N tau) and the mismatch of the densities are left out | |
| orbits | counted for small m, a cubic with exact coefficients per residue class above, tested on counts not used for it | the test fails |
| <u-l> | (6) with one residual per band, at 2^3 k-points, against the trial cutoff. **Assumed**: the losses of the bands add, with the larger of the two u in both denominators | |
| n | smallest cutoff E for which the Schur complement (8) with a rank-2 lift gives third level >= nu at a few k-points including the one where band 3 is lowest. **Assumed** form | |
| CPU s per k-point | rehearsal in the style of `kpoint` of `../rhfpsp/estimate.py`: trial vectors, 2 exact residuals, 2 densities, 1 exact count. CPU time, not wall time | helium's 6.7 s do not come back within a factor 1.5 |

Range: **central** as above. **Low**: nu = bottom of band 3 itself, half the time per k-point, <u-l> = 0. **High**: nu 0.02 Ry below it, b raised by 5%, twice the time.
<u-l> is taken from the table at the cutoff of the rehearsal.

The certificate of helium is wider (5.07e-4 Ry) than this formula says at m = 40 (4.0e-4 in the note), so a width close to the limit does not count as safely below it.

## Test of the estimator, first

Run on helium with its own inputs: the smallest m with width <= 1e-3 must be between 36 and 42, the width at m = 40 between 3.5e-4 and 6e-4 Ry, and the check at m = 40
between 2 and 4.5 CPU h. Otherwise we repair the estimator before any LiH number.

## If it is a no-go

From the same numbers, with the time per k-point unchanged:

1. **Largest strip.** `sharp` of `estimate3d.py` gives the |y| up to which Re S(H(k+iy) - mu) stays positive. We use it as the strip in A and B, with the mesh of the counts infinitely fine.
   This is an upper limit for the gain, and counting at complex k would cost more per point.
2. **Local gap.** mu may depend on k, so the smallest direct gap replaces the indirect one. The shift y must be the same for all k in the aliasing sum, so the worst k still
   decides. A finer mesh of counts near that k can remove h; we report both.

We also report the g, and separately the b, that would give a go with everything else unchanged.

## What we expect

Only a guess, from knowing that the Li 1s level lies several Ry below the gap and that b must cover it: the strip is much narrower than helium's, so a no-go. We
write it down so that the reader can judge whether it influenced the choices above.

## Changes, 2026-12-28, after the first numbers

The limits are unchanged. For each change we say what we had seen.

- **Orbits** are counted exactly for every m with Burnside's lemma instead of a fitted cubic. It is exact, so no number of LiH could influence it; the ground state at 4^3 may have been known by then.
- **Count (8)**: fewer pairs (a, b), 0.25 to 0.75 in steps of 0.1, and cutoffs 20 to 50 Ry only, because the first run was too slow. We had seen the gap, b(a)
  and the strip. Fewer pairs can only make the count look harder.
- **(6)**: the first run gave an infinite <u-l>. The code we import tries sigma >= 0.02, and at X, where the top of band 2 is 0.045 Ry below nu, no such sigma
  leaves positive denominators. We now go down to 1e-4; (6) allows every sigma in (0, 1]. We had seen the low estimate (m = 922).
- **Trial cutoff** of the rehearsal: 800 Ry instead of 600. At 600 Ry <u-l> = 1.3e-7, which (9)' multiplies by 2.8e4, so no m reached 1e-3 Ry. We had seen that the
  central and high estimates did not exist at 600 Ry.
- **An extra line**, `finest_gap_result`: the central estimate with the gap of the finest DFTK grid. We had seen the gap move by 0.0049 Ry from 4^3 to 8^3, just inside
  the 0.005 Ry of the table.
- The criterion "the last step in Ecut changes b by at most 1%" fails for a >= 0.85 (1.2, 2.3 and 4.9%). It holds at every a up to 0.8. The widest strip is at a = 0.45.
