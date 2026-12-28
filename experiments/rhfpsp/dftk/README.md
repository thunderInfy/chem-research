# The helium model with DFTK

This computes the energy per cell of the model in section 1 of [`notes/rhf-local-psp.md`](../../../notes/rhf-local-psp.md) with
[DFTK](https://dftk.org), a plane-wave code in Julia that shares no code with ours. It is a test in floats of the interval that `../check.py`
proves. The results and what they mean are in the note, under "Compared with DFTK".

| file | |
|---|---|
| `PLAN.md` | runs, error estimate and verdict rule, committed before any energy was computed |
| `run.jl` | the model, the checks of its setup, and all runs |
| `results.toml` | written by `run.jl`; energies and levels in Ry |
| `Project.toml`, `Manifest.toml` | the environment: DFTK 0.8.2, PseudoPotentialData 0.3.3 |

**To run it**, from the root of the repository, with Julia 1.10 (we used 1.10.14):

    julia --project=experiments/rhfpsp/dftk -e 'using Pkg; Pkg.instantiate()'
    julia --project=experiments/rhfpsp/dftk experiments/rhfpsp/dftk/run.jl

Runs that are already in `results.toml` are skipped, so move that file away to compute everything again. With a number as argument, the script
makes only the 4×4×4 runs with cutoffs up to that many Hartree; `run.jl 150` is a quick trial. The first command compiles DFTK, which took us 10 minutes.
The self-consistent runs took 17 minutes together on one thread and 3.9 GB of memory at the peak.

The script passes the parameters of the note to DFTK. It also compares them with the helium entry that DFTK users get from PseudoPotentialData, family
`cp2k.nc.sr.lda.v0_1.semicore.gth`, which Julia downloads from
[PseudoLibrary v0.2.1](https://github.com/JuliaMolSim/PseudoLibrary/releases/download/v0.2.1/cp2k.nc.sr.lda.v0_1.semicore.gth.tar.gz) (accessed 2026-12-28).

The merge check does not run Julia. `tests/test_rhfpsp_dftk.py` only applies the rules of `PLAN.md` to `results.toml`.
