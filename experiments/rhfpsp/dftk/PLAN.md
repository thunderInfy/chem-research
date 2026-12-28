# Plan: the energy of the helium model with DFTK

Written and committed before DFTK computed any energy of this model. Later changes, if any, are listed at the end with their reason.

**Question.** Does the energy per cell that DFTK gives for the model of section 1 of `notes/rhf-local-psp.md` lie in the interval
−1.40586310 ≤ E_inf ≤ −1.40535577 Ry that our checker printed?

**Model.** Set up from section 1 of the note, not from our code: fcc, a = 7.4 bohr, one He at the origin of the primitive cell, two electrons,
no spin polarisation, no temperature. Potential: GTH/HGH, Z = 2, r_loc = 0.2, C1 = −9.11202340, C2 = 1.69836797 Ha, no projectors. Terms: Kinetic,
AtomicLocal, Hartree. DFTK works in Hartree; 1 Ha = 2 Ry. Ecut in DFTK bounds |k+G|²/2 in Ha, so 300 Ha is the 600 Ry of the note.

**Runs**, each a self-consistent field from the default start, density change below 1e-10 (DFTK's own measure), symmetry on:

| series | k-grid | Ecut, Ha |
|---|---|---|
| cutoff | Γ-centred 4³ | 100, 150, 200, 250, 300, 350 |
| k-grid | Γ-centred 2³, 4³, 6³, 8³ and 6³ shifted by (½, ½, ½) of a step | 300 |
| combined | Γ-centred 8³ | 350 |

The last run gives the reported energy. If the cost of a series, extrapolated from its small members, would bring the total above 1 CPU-hour, 350 becomes 300
(and 300 becomes 250) in the k-grid and combined runs.

**Error estimate, from DFTK's numbers alone:**

- cutoff: |E(350) − E(300)| on the 4³ grid. This is taken as the error that is left at 350, which is cautious if the differences of the series at least halve at each step. We check that they do.
- k-grid: the larger of |E(8³) − E(6³)| and |E(8³) − E(6³ shifted)| at 300 Ha.
- self-consistency: the change of the energy in the last iteration of the combined run.
- error estimate = the sum of the three. It is an estimate, not a bound.
- additivity: E(8³, 350) against E(8³, 300) + E(4³, 350) − E(4³, 300). A difference above the error estimate is reported and added to it.

**Converged** means that each of the three is at most 1e-5 Ry. If the k-grid is not, 10³ and then 12³ follow; if the cutoff is not, 400 Ha on 4³.
If that is still not enough, we report the larger error.

**Verdict.** With E and its error estimate e: *inside* if [E − e, E + e] lies in the interval, *outside* if it does not meet it, otherwise *undecided*. A result
that is outside is reported as it is. The setup is changed afterwards only for an error that can be shown without looking at the energy, and the first result stays on record.

**Also compared**, not part of the verdict:

- Levels with the density of the combined run: lambda_1 at (1, ½, 0) and lambda_2 at L, in units of 2π/a. The note has −0.08325 and 0.6354 Ry, with V_0 = 0 and no Hartree term at G = 0. We check in the source of DFTK that it has the same zero.
- The term PspCorrection against our −0.000137 Ry per cell, and the Ewald energy, which the note does not give.
- Negative control: the Hartree term with factor ½, on the 4³ grid at 300 Ha.

**Limits.** At most 2 threads, below 4 GB of memory, about 1 CPU-hour.
