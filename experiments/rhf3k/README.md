# rhf3k: certified energy per cell of one 3D model crystal, over the full Brillouin zone

`E_low <= E_inf <= E_high`, where `E_inf` is the infimum of the reduced Hartree–Fock energy per cell (Hartree term, no exchange
or correlation) with the integral over the whole Brillouin zone. [rhf3](../rhf3/) does the same with the average over a fixed
k-grid; here the grid is only a tool of the proof. It needs a gap at every k, and the checker proves that gap from the grid
points. The proof, the results and the limits are in [notes/rhf-kgrid-3d.md](../../notes/rhf-kgrid-3d.md).

**The crystal, *ionic*, was chosen because it is easy:** its gap is about 19 times the width of its occupied band, and it has one
electron pair per cell. It is a model crystal, not a material. For the crystal certified in rhf3 the same method would cost
about 24 CPU-hours (an estimate in the note).

```
uv run experiments/rhf3k/check.py experiments/rhf3k/certificates/ionic.json   # check (about 9 min, 11 CPU-minutes)
uv run experiments/rhf3k/check.py experiments/rhf3k/certificates/deep.json    # the test crystal (about 15 s)
uv run experiments/rhf3k/make.py ionic                                        # produce (about 10 min)
uv run experiments/rhf3k/make.py ionic 12 32 16 32                            # width for other pairs M ECUT, writes nothing
uv run experiments/rhf3k/test_rhf3k.py                                        # all tests (2 to 4 min)
uv run experiments/rhf3k/compare.py                                           # independent float energies (about 8 min)
```

**The complete check of `ionic.json` is not in the merge gate**, because it is too slow for it. Run the first command. The gate
checks its fields, that its k-points fill the grid, and two of its 288 k-points. It checks `deep.json` in full. That is the same
crystal with V three times as large, on a 6×6×6 grid with a low cutoff. It is there for the tests only, and its width of 8.8 Ry
says nothing useful about the energy. The class `Slow` in `test_rhf3k.py` is not in the gate either.

Times are from a shared machine under load, with 2 processes for `check.py`.

## Certificate

All numbers except integers such as `grid` are strings (decimals or fractions) and are read exactly.

| field | meaning |
|---|---|
| `model` | as in rhf3 (fcc, cubic constant `a_bohr`, `V_ry` = {G: V_G} with one member per orbit of the 12 symmetries, pairs per cell), with `k` = "full zone" instead of a grid |
| `precision_bits` | Arb working precision |
| `E_low`, `E_high` | the claim, Ry per cell |
| `proof.grid` | m: the proof uses the m×m×m Γ-centred grid |
| `proof.rho` | any trial density, one coefficient per orbit |
| `proof.ecut` | plane-wave cutoff of the inertia counts, in Ry |
| `proof.gap` | `mu`, `g`: at every grid point N levels lie below mu−g and the others above mu+g |
| `proof.energy` | `a`, `b` of the kinetic bound and `eta`, the half-width of the strip, for the k-grid error of the energy |
| `proof.density` | the same for the density, with `t` of the constant c_w and `rel`, the size of the perturbation relative to the kinetic energy |
| `proof.vectors` | `a`, `b`, `t` used for the error of the trial states |
| `proof.kinetic_ecut` | plane-wave cutoff of the count that proves `a`, `b` in the full space |
| `proof.kpoints`, `levels`, `C` | for one k of each orbit: lower bounds on the N lowest levels, and N trial vectors with cutoff `proof.trial_ecut` |

The checker prints the three parts of the proven width: k-grid, density and linear problem. If the gap, the kinetic bound or the
strip is not proven, both bounds are UNKNOWN. A certificate is about the model printed in it. Compare that with the one you care
about.

## What you trust when `check.py` says VERIFIED

- the proof in sections 1 to 3 of the note, and steps 1 to 4 of [notes/rhf-3d.md](../../notes/rhf-3d.md) for the levels. A second
  reader from the team has read the "Additions for the checker" in section 3 and `check.py` line by line and found no error, and
  reran the complete check of `certificates/ionic.json`: ALL VERIFIED, same interval, 793 s with 2 processes on a busy machine.
  There has been no outside review;
- `check.py` (about 300 lines); the matrices, symmetries, inertia counts and trial-state sums of `../rhf3/check.py`, and
  `negatives` and the number parsers of `../band1/check.py`, both unchanged;
- python-flint 0.9.0 and FLINT, CPython and the hardware.

Not trusted: `make.py`, `compare.py`, numpy, scipy, any eigensolver, whether the SCF loop converged.
