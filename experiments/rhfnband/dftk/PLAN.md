# Plan: the energy per cell of hcp helium with DFTK

Written and committed before DFTK computed anything for this crystal, and before we knew of any interval from `../check.py`. Later changes, if any,
are listed at the end with their reason.

**Question.** What is the energy per cell of the model below, in the limit of an infinite k-grid and an infinite cutoff? `../check.py` is to prove an interval
for the same number. This is a float reference with an estimated error, made without knowing that interval. The two are compared later, elsewhere.

**Model**, from the notes and not from our code.

- Reduced Hartree–Fock, closed shell, no exchange, no correlation (`notes/rhf-local-psp.md`, section 1). Terms: Kinetic, AtomicLocal, Hartree. No temperature.
- Potential GTH/HGH, He q2: Z = 2, r_loc = 0.2 bohr, C1 = −9.11202340, C2 = 1.69836797 Ha, no projectors.
- The potential and the Hartree term are 0 at G = 0. The Ewald energy and the G → 0 rest of the potential are left out; the script prints both, separately.
- hcp (`notes/nband-zone.md`, section 1.2): a² = 27.38 bohr², c/a = √(8/3), a_1 and a_2 at 120°, a_3 perpendicular, atoms at ±(1/3, 2/3, 1/4).
  Two atoms, four electrons, two occupied bands.
- Unit: Ry per cell of two atoms. DFTK works in Hartree, 1 Ha = 2 Ry. Ecut bounds |k+G|²/2 in Ha.

**Checked before the first energy:** the cell volume (202.61 bohr³), 12 neighbours at distance a, the number of symmetries (24), the number of electrons,
the parameters against the entry in DFTK's library, and DFTK's Fourier coefficients of one atom against formula (1) of the helium note.

**Runs.** Each is a self-consistent field from the default start, density change below 1e-10 (DFTK's own measure), symmetry on, all grids centred at Γ.

| series | k-grid | Ecut, Ha |
|---|---|---|
| cutoff | 4×4×3 | 100, 150, 200, 250, 300, 350 |
| k-grid | 4×4×3, 6×6×4, 6×6×5, 8×8×4, 8×8×5 | 200 |
| combined | 8×8×5 | 350 |

The last run gives the reported energy, as it is, with no extrapolation. 8×8×5 repeats the crystal after about 42 bohr in the plane and 43 along c. 6×6×5 and
8×8×4 change one direction at a time. The k-grid series is at 200 Ha to save time; the additivity check below shows whether that matters.

**Error estimate, from DFTK's numbers alone:**

- cutoff: |E(350) − E(300)| on 4×4×3. We check that the differences of the series at least halve at each step; then this is cautious for what is left at 350.
- k-grid: the largest of |E(8×8×5) − E(g)| for g = 6×6×4, 6×6×5, 8×8×4, at 200 Ha.
- self-consistency: the change of the energy in the last iteration of the combined run.
- additivity: |E(8×8×5, 350) − E(8×8×5, 200) − E(4×4×3, 350) + E(4×4×3, 200)|.
- error estimate = the sum of the four. It is an estimate, not a bound.

**Target:** each of the first three at most 1e-5 Ry. If the k-grid misses it, 10×10×6 follows; if the cutoff does, 400 Ha on 4×4×3. If the combined run would
take more than 1.5 CPU hours, extrapolated from the smaller ones, its cutoff becomes 300 Ha, and we say so.

**Levels**, in Ry, V_0 = 0:

- With the density of 8×8×5 at 200 Ha: bands 1 to 3 on the whole 21×21×13 grid. This finds where band 2 is highest and band 3 lowest on that grid.
- With the density of the combined run, at 350 Ha: bands 1 to 3 at these two points and at Γ, (0, 3, 2), (5, 5, 1) and (2, 9, 4), in units of (1/21, 1/21, 1/13).
  Reported: the highest level of band 2, the lowest of band 3, and at the four points the sum of the two lowest levels. Also the two extrema over the
  8×8×5 grid itself.
- Error of the two-level sums: the change from 300 to 350 Ha with the 4×4×3 densities, plus the change from 6×6×4 to 8×8×5 at 200 Ha.

**Negative control.** The Hartree term with factor ½, 4×4×3 at 200 Ha, against the run with factor 1. The energy must move by far more than the error estimate.

**Limits.** One thread for Julia and BLAS together, `nice -n 19`, below 4 GB.

**What is not done.** No parameter is changed after an energy has been seen, except for an error that can be shown without looking at the energy. In that case the
first result stays on record.

## Later changes

- 2026-12-29: an interim energy was written down in `README.md` before the combined run, because of a time limit. The plan is unchanged.
- 2026-12-29: two departures in the combined run, both from "Limits". It ran at normal priority instead of `nice -n 19`, because at low priority it got almost
  no CPU time. Its peak memory was 4.12 GB, above the 4 GB. Neither changes what is computed. The run was stopped once and made again from the start with the
  same script and settings.
