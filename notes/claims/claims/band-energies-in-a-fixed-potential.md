Number: 120

| [Band energies in a fixed potential](#band-energies-in-a-fixed-potential) | verdict on given bounds | `band1` |

### Band energies in a fixed potential

- **Names in the code:** `band1/1`, `cosine-1d`, `diamond-local-pseudopotential`
- **Meaning:** At each listed k-point, the j-th band energy (or a gap) of the operator with the printed potential lies between the two bounds of the certificate.
- **Answer:** VERIFIED, REFUTED or UNKNOWN for each pair of bounds.
- **Program:** `experiments/band1/check.py`; [how to run it](../experiments/band1/README.md)
- **Our files:** `experiments/band1/check.py`
- **Search, not trusted:** `experiments/band1/make.py`
- **Outside packages:** `python-flint`
- **Proof:** [dft-scoping.md, section 1](dft-scoping.md#1-the-bounds-and-their-proof).
- **Read by:** not recorded.
- **Assumptions:** the line "assumes:" of the output, printed by the function `check`: the model as printed, with exact decimals, and the listed k-points only. It is not a statement about silicon.
