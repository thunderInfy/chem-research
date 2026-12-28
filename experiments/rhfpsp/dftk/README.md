# The helium model with DFTK

This computes the energy per cell of the model in section 1 of [`notes/rhf-local-psp.md`](../../../notes/rhf-local-psp.md) with
[DFTK](https://dftk.org), a plane-wave code in Julia that shares no code with ours. It is a test in floats of the interval that `../check.py`
proves. The results and what they mean are in the note, under "Compared with DFTK".

| file | |
|---|---|
| `PLAN.md` | runs, error estimate and verdict rule, committed before any energy was computed |
| `run.jl` | the model, the checks of its setup, and all runs |
| `results.toml` | written by `run.jl`; energies and levels in Ry |
| `PLAN-levels.md` | two levels with our operator: the runs, the errors and the verdict rule, committed before any of these levels was computed; later changes at its end |
| `levels_input.py` | writes the coefficients of the certificate's density and of the W of `../kpoint.py`, and our intervals, to `cache/` |
| `levels.jl` | the levels with our W, with the two differences to DFTK's own run separately, and the controls |
| `levels.toml` | written by `levels.jl`; levels in Ry, residual norms in Ha |
| `Project.toml`, `Manifest.toml` | the environment: DFTK 0.8.2, PseudoPotentialData 0.3.3 |

**To run it**, from the root of the repository, with Julia 1.10 (we used 1.10.14):

    julia --project=experiments/rhfpsp/dftk -e 'using Pkg; Pkg.instantiate()'
    julia --project=experiments/rhfpsp/dftk experiments/rhfpsp/dftk/run.jl

Runs that are already in `results.toml` are skipped, so move that file away to compute everything again. With a number as argument, the script
makes only the 4×4×4 runs with cutoffs up to that many Hartree; `run.jl 150` is a quick trial. The first command compiles DFTK, which took us 10 minutes.
The self-consistent runs took 17 minutes together on one thread and 3.9 GB of memory at the peak.

The two levels need our intervals at the two k-points. `check.py trial` computes them, in about 20 s, and writes them to LOG, which must be a new file:

    uv run experiments/rhfpsp/check.py trial experiments/rhfpsp/certificates/helium-40.json LOG 40,20,0 20,20,20
    uv run experiments/rhfpsp/dftk/levels_input.py LOG
    julia --project=experiments/rhfpsp/dftk experiments/rhfpsp/dftk/levels.jl

`levels.jl certificate` and `levels.jl scf` do the two independent parts, which can run at the same time; `levels.jl` then does the rest.

`run.jl` passes the parameters of the note to DFTK. It also compares them with the helium entry that DFTK users get from PseudoPotentialData, family
`cp2k.nc.sr.lda.v0_1.semicore.gth`, which Julia downloads from
[PseudoLibrary v0.2.1](https://github.com/JuliaMolSim/PseudoLibrary/releases/download/v0.2.1/cp2k.nc.sr.lda.v0_1.semicore.gth.tar.gz) (accessed 2026-12-28).

The merge check does not run Julia. `tests/test_rhfpsp_dftk.py` only applies the rules of `PLAN.md` to `results.toml`, and
`tests/test_rhfpsp_levels.py` those of `PLAN-levels.md` to `levels.toml`.
