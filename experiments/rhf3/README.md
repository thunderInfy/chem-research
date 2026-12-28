# rhf3: certified total energy of a self-consistent model crystal in 3D

`E_low <= E_min <= E_high`, where `E_min` is the infimum of the reduced Hartree–Fock energy (Hartree term, no exchange
or correlation) over all density matrices of a model crystal on a fixed k-grid. The crystal is an fcc lattice with four
electron pairs per cell and a potential with three shells of Fourier coefficients. It is not silicon or any other real
material. The proof, the results and the limits are in [notes/rhf-3d.md](../../notes/rhf-3d.md).

```
uv run experiments/rhf3/check.py experiments/rhf3/certificates/small.json   # check, width 5.2e-5 Ry (4 s)
uv run experiments/rhf3/check.py experiments/rhf3/certificates/*.json       # check all (minutes; full: width 1.2e-8 Ry)
uv run experiments/rhf3/make.py small                                       # produce one (all without a name)
uv run experiments/rhf3/test_rhf3.py                                        # test
uv run experiments/rhf3/split.py                                            # where the width comes from
uv run experiments/rhf3/compare.py                                          # independent float energies
```

| certificate | k-grid | Ecut lower bound | rho cut at | Ecut trial state |
|---|---|---|---|---|
| `tiny` | 2×2×2 | 14 | 11 | 14 |
| `small` | 2×2×2 | 40 | 40 | 50 |
| `full` | 2×2×2 | 80 | 80 | 100 |
| `grid4` | 4×4×4 | 60 | 60 | 70 |

Cutoffs are values of \|k+G\|² or \|G\|² in units of (2π/a)². `tiny` has a useless width and exists for the tests. The
merge check covers `tiny` and `small`.

## Certificate

Numbers are strings (decimals or fractions) or integers, and are read exactly.

| field | meaning |
|---|---|
| `model` | fcc, `a_bohr`, kinetic term −Δ (Ry), spin factor 2, `grid` m (m×m×m, Γ-centred), electron pairs per cell, `V_ry` = {"h k l": V_G} for one G of each symmetry orbit |
| `precision_bits` | Arb working precision |
| `E_low`, `E_high` | the claim, Ry per cell |
| `kpoints` | one k of each symmetry orbit of the grid, in units of 2π/a |
| `lower` | `ecut`; `rho`, any trial density as {"h k l": rho_G}; `levels`, for each k lower bounds on the lowest levels of −Δ + V + V_rho; `level_max`, a number no smaller than any of them |
| `upper` | `ecut`; `C`, for each k the integer columns that span the occupied space, one entry per plane wave in lexicographic order |

The symmetry group is the 12 coordinate permutations with and without inversion.

## What you trust when `check.py` says VERIFIED

- the proof in section 3 of the note;
- `check.py` (about 310 lines), and from `../band1/check.py`, which is unchanged, `negatives` and the number parsers;
- python-flint 0.9.0 and FLINT, CPython and the hardware.

Not trusted: `make.py`, numpy, scipy, any eigensolver, whether the SCF loop converged.
