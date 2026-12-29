# The hcp helium model with DFTK

A float reference for the energy per cell that `../check.py` is to enclose, computed with [DFTK](https://dftk.org), a plane-wave code in Julia that shares
no code with ours. It was made without knowing any interval for this crystal. The comparison is written elsewhere, when both numbers exist.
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

2026-12-29. The planned runs are done except 8×8×5 at 200 Ha (with the bands on 21×21×13), the combined run 8×8×5 at 350 Ha, and the summary.
They are still running, and `results.toml` will be completed.

**Interim energy, not the planned number:** E(8×8×4, 200) + [E(4×4×3, 350) − E(4×4×3, 200)] = **−2.811858 Ry per cell**. It is computed from the runs of the commit
"[rhfnband] DFTK hcp helium: cutoff series, k-grids up to 8x8x4 and the control".

| difference | Ry per cell |
|---|---|
| cutoff: \|E(4×4×3, 350) − E(4×4×3, 300)\| | 2.5e-7 |
| k-grid: largest difference of E(8×8×4, 200) from E(6×6×4, 200) and E(6×6×5, 200) | 1.2e-7 (from 6×6×5) |

The sum assumes that the errors of the cutoff and of the k-grid add, which the combined run will test. The interim energy is an estimate and not a bound. The two
differences together are 4e-7, so we give six decimals.

Control: the factor ½ in the Hartree term lowers the energy by 1.3947 Ry per cell on 4×4×3 at 200 Ha.
