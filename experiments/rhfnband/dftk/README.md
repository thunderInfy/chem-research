# The hcp helium model with DFTK

A float reference for the energy per cell that `../check.py` is to enclose, computed with [DFTK](https://dftk.org), a plane-wave code in Julia that shares
no code with ours. The plan, the script and all settings were fixed before any interval for this crystal was known. The interval was committed before the last
run was made again, but nothing was changed for it. The comparison is in [`notes/nband-zone.md`](../../../notes/nband-zone.md), section 11.5.
The set-up follows [`experiments/rhfpsp/dftk`](../../rhfpsp/dftk/README.md), which did the same for fcc helium.

| file | |
|---|---|
| `PLAN.md` | model, runs and error estimate, committed before anything was computed; later changes at its end |
| `run.jl` | the model, the checks of its set-up, all runs and the error estimate |
| `results.toml` | written by `run.jl`; energies and levels in Ry per cell of two atoms, residual norms in Ha |
| `fixed_density.jl` | the sums of the two lowest levels at our fixed density, without a self-consistent step; what it should show was committed before the run |
| `fixed_density.toml` | written by `fixed_density.jl`, in Ry, residual norms in Ha |
| `Project.toml`, `Manifest.toml` | the environment, copied from the fcc run: DFTK 0.8.2, PseudoPotentialData 0.3.3 |

**To run it**, from the root of the repository, with Julia 1.10 (we used 1.10.14):

    julia --project=experiments/rhfnband/dftk -e 'using Pkg; Pkg.instantiate()'
    julia --project=experiments/rhfnband/dftk --heap-size-hint=1500M experiments/rhfnband/dftk/run.jl

`run.jl setup` makes only the checks of the set-up and computes no energy. Runs that are already in `results.toml` are skipped, so move that file away
to compute everything again. The merge check does not run Julia.

The parameters of the pseudopotential are those of the note. The script compares them with the helium entry of PseudoPotentialData, family
`cp2k.nc.sr.lda.v0_1.semicore.gth`, which Julia downloads from
[PseudoLibrary v0.2.1](https://github.com/JuliaMolSim/PseudoLibrary/releases/download/v0.2.1/cp2k.nc.sr.lda.v0_1.semicore.gth.tar.gz) (accessed 2026-12-29).

## State

2026-12-29. All planned runs are done. **The planned energy, 8×8×5 at 350 Ha: −2.8118584 Ry per cell, error estimate 4e-7 Ry.** It is an estimate and not a
bound. The error estimate is the sum of the four differences that `PLAN.md` fixed beforehand:

| difference | Ry per cell |
|---|---|
| cutoff: \|E(4×4×3, 350) − E(4×4×3, 300)\| | 2.5e-7 |
| k-grid at 200 Ha: largest difference of E(8×8×5) from E(6×6×4), E(6×6×5) and E(8×8×4) | 0.7e-7 (from 8×8×4) |
| self-consistency: last change of the energy in the combined run | below 1e-13 |
| additivity: \|E(8×8×5, 350) − E(8×8×5, 200) − E(4×4×3, 350) + E(4×4×3, 200)\| | 0.6e-7 |
| sum | 3.8e-7 |

The cutoff differences on 4×4×3 at least halve at each step, as the plan asks. All runs converged, and the targets of the plan (1e-5 Ry each) are met.

Additivity: from 200 to 350 Ha the energy falls by 1.9273e-5 Ry on 4×4×3 and by 1.9331e-5 Ry on 8×8×5. The two effects differ by 0.3 %, so the errors of the
cutoff and of the k-grid add well here.

**The interim energy stays on record.** Before the combined run we gave E(8×8×4, 200) + [E(4×4×3, 350) − E(4×4×3, 200)] = −2.811858 Ry per cell. Planned minus
interim, both unrounded, is −1.3e-7 Ry: −0.7e-7 from 8×8×5 in place of 8×8×4 and −0.6e-7 from the additivity.

**Levels**, in Ry with V_0 = 0; k in units of the reciprocal lattice vectors:

| | highest of band 2 | lowest of band 3 | largest residual, Ha |
|---|---|---|---|
| all of 21×21×13, density of 8×8×5 at 200 Ha | −0.084104 at (5/21, 5/21, 0) | 0.635386 at Γ | 1.0e-7 |
| the same two points, density of the combined run, 350 Ha | −0.084106 | 0.635386 | 0.6e-7 |
| 8×8×5, density of the combined run, 350 Ha | −0.083823 at (1/4, 1/4, 0) | 0.635386 at Γ | 1.0e-7 |

These are levels at the points of the grids, not the band edges of the crystal. The 8×8×5 grid has a higher level in band 2 than 21×21×13, because (1/4, 1/4, 0) is
not a point of the finer grid. The sums of the two lowest levels at four points are in `results.toml`.

Control: the factor ½ in the Hartree term lowers the energy by 1.3947 Ry per cell on 4×4×3 at 200 Ha.

Two departures from the plan, both in the last run (8×8×5 at 350 Ha): it ran at normal priority instead of `nice -n 19`, and its peak memory was 4.12 GB, above the
limit of 4 GB. That run was stopped once, because it got almost no CPU time, and made again from the start.

## The levels at our fixed density

At (0, 0, 0), (0, 3, 2), (2, 9, 4) and (5, 5, 1), in units of (1/21, 1/21, 1/13), DFTK's sums of the two lowest levels in `results.toml` lie above our interval
[l, ubar] ([`rows.csv`](../runs/hcp-21-21-13/rows.csv)) by 1.06e-6 to 1.35e-6 Ry, more than ten times their own error estimate (below 1e-7). The two are not
the same quantity: l and ubar are for the Hamiltonian of the fixed density `experiments/rhfhcp/rho.json`, DFTK's sums for its own self-consistent density. A level
moves to first order with the density, the energy only to second. `fixed_density.jl` tests this: it puts our density into DFTK. The prediction, written
before the run: the sums then lie in [l, ubar] up to the cutoff error.

| k | sum at our density, 200 Ha | 300 Ha | 350 Ha | l | ubar |
|---|---|---|---|---|---|
| (0, 0, 0) | −0.471935523 | −0.471943765 | −0.471943872 | −0.471944036 | −0.471943868 |
| (0, 3, 2) | −0.439730968 | −0.439739250 | −0.439739361 | −0.439739525 | −0.439739356 |
| (2, 9, 4) | −0.229350820 | −0.229361149 | −0.229361286 | −0.229361480 | −0.229361281 |
| (5, 5, 1) | −0.248955462 | −0.248965540 | −0.248965674 | −0.248965877 | −0.248965669 |

At 350 Ha all four lie inside, about 4.5e-9 Ry below ubar and 1.6e-7 to 2.0e-7 Ry above l. At 200 and 300 Ha they lie above ubar, by 8e-6 to 1e-5 and by about
1.0e-7 to 1.3e-7 Ry. That is the expected side, since a smaller basis gives higher levels. The last step, 300 to 350 Ha, is 1.1e-7 to 1.4e-7 Ry, so the sums are
not converged to the margin at ubar; they can only fall further, and l is farther away than that last step.

DFTK's own density (8×8×5) minus ours, both at the same cutoff, moves the four sums, in the order of the table, by +1.07, +1.09, +1.35 and +1.32 · 1e-6 Ry at
350 Ha. That is the whole excess over ubar. At 200 Ha the same difference is −4.4, −4.5, −5.5 and −5.4 · 1e-6 Ry: DFTK's own density depends on the cutoff, ours
does not. The 4×4×3 density is too far from the 8×8×5 one for this (its sums differ by 3.6e-5 to 4.5e-5 Ry at 350 Ha), so we took the stored 8×8×5 runs.

Checks: on DFTK's grid the density integrates to 4 electrons and has the 24 symmetries of the crystal (relative error 1e-15; with the signs of the odd l
removed on purpose it is 1). It is large at the atoms, not at the other pair of sites with the same symmetry. Our potential is cut at |G|² ≤ 711 (2π/a)² and
DFTK's is not; cutting it there changes the sums by less than 1e-12 Ry. The largest residual is 1e-9 Ha, the peak memory 2.5 GB.
