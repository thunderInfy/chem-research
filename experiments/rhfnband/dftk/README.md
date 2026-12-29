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
