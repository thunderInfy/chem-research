# rhf1k: certified energy per cell of a 1D crystal, over the full Brillouin zone

`E_low <= E_inf <= E_high`, where `E_inf` is the infimum of the reduced Hartree–Fock energy per cell (Hartree term, no exchange
or correlation) with the integral over the whole Brillouin zone. [rhf1](../rhf1/) does the same with the average over a fixed
k-grid; here the grid is only a tool of the proof. It needs a gap at every k, and the checker proves that gap from the grid
points. The model, the proof, the results and the limits are in [notes/rhf-kgrid-1d.md](../../notes/rhf-kgrid-1d.md).

```
uv run experiments/rhf1k/make.py                                          # produce (about 20 s)
uv run experiments/rhf1k/check.py experiments/rhf1k/certificates/*.json   # check (about 4 s)
uv run experiments/rhf1k/test_rhf1k.py                                    # test (about 10 s)
uv run experiments/rhf1k/make.py --table                                  # width against the number of k-points (about 1 min)
uv run experiments/rhf1k/compare.py                                       # independent float energies (a few minutes)
```

## Certificate

All numbers except integers such as `n` are strings (decimals or fractions) and are read exactly.

| field | meaning |
|---|---|
| `model` | cell length 2π, kinetic term −d²/dx² (no 1/2), spin factor 2, `k` = "full zone", electron pairs per cell, `V` = {G: V_G} for G > 0 (even potential, V_0 = 0), `kappa` |
| `precision_bits` | Arb working precision |
| `E_low`, `E_high` | the claim, energy per cell |
| `proof.n` | the grid k = i/n used in the proof |
| `proof.ecut`, `proof.rho` | plane-wave cutoff of the inertia counts; any trial density as {G: rho_G} for G > 0 |
| `proof.gap` | `mu`, `g`: at every grid point no level lies in (mu−g, mu+g) and exactly N lie below |
| `proof.eta` | half-width of the strip used for the energy |
| `proof.density_strip` | `eta`, `r`: the strip and the size of the perturbation used for the density |
| `proof.points` | for each k = i/n in [0, ½]: `levels`, lower bounds on the N lowest levels; `first_G` and `C`, whose N columns are trial vectors on the plane waves `first_G`, `first_G`+1, … |

The checker prints the three parts of the proven width: k-grid, density and linear problem. If the gap or the strip is not
proven, both bounds are UNKNOWN.
A certificate is about the model printed in it. Compare that with the one you care about.

## What you trust when `check.py` says VERIFIED

- the proof in sections 1, 3 and 4 of the note, and section 1 of [notes/dft-scoping.md](../../notes/dft-scoping.md) for the
  level bounds;
- `check.py` (about 190 lines); `Linear`, `projector`, `coefficients` and `fields` from `../rhf1/check.py`, and `matrix`,
  `negatives` and the number parsers from `../band1/check.py`, both unchanged;
- python-flint 0.9.0 and FLINT, CPython and the hardware.

Not trusted: `make.py`, numpy, any eigensolver, whether the SCF loop converged.
