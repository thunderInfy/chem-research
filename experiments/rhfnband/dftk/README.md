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
