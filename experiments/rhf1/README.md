# rhf1: certified total energy of a self-consistent model in 1D

`E_low <= E_min <= E_high`, where `E_min` is the infimum of the reduced Hartree–Fock energy (Hartree term, no exchange
or correlation) over all density matrices in a periodic 1D cell with a fixed k-grid. The model, the proof, the results and
the limits are in [notes/rhf-1d.md](../../notes/rhf-1d.md).

```
uv run experiments/rhf1/make.py                                         # produce (about 1 min)
uv run experiments/rhf1/check.py experiments/rhf1/certificates/*.json   # check (a few seconds)
uv run experiments/rhf1/test_rhf1.py                                    # test (about 10 s)
uv run experiments/rhf1/split.py                                        # where the width comes from (about 1 min)
uv run experiments/rhf1/compare.py                                      # independent float energies (about 90 s)
```

## Certificate

All numbers except integers such as `n` are strings (decimals or fractions) and are read exactly.

| field | meaning |
|---|---|
| `model` | cell length 2π, kinetic term −d²/dx² (no 1/2), spin factor 2, k = `shift` + i/`n`, electron pairs per cell, `V` = {G: V_G} for G > 0 (even potential, V_0 = 0), `kappa` |
| `precision_bits` | Arb working precision for the level bounds |
| `E_low`, `E_high` | the claim, energy per cell |
| `lower` | `ecut`; `rho`, any trial density as {G: rho_G} for G > 0; `levels`, for each k lower bounds on the lowest levels of −d²/dx² + V + V_rho |
| `upper` | for each k a list of `weight`, `first_G`, `C`: gamma_k = sum of weight × projector on the columns of `C`, whose rows are the plane waves `first_G`, `first_G`+1, … |

The checker prints the two parts of the proven width: density term and linear problem.
A certificate is about the model printed in it. Compare that with the one you care about.

## What you trust when `check.py` says VERIFIED

- the proof in section 2 of the note, and section 1 of [notes/dft-scoping.md](../../notes/dft-scoping.md) for the level bounds;
- `check.py` (about 210 lines), and from `../band1/check.py`, which is unchanged, `matrix`, `negatives` and the number parsers;
- python-flint 0.9.0 and FLINT, CPython and the hardware.

Not trusted: `make.py`, numpy, mpmath, any eigensolver, whether the SCF loop converged.
