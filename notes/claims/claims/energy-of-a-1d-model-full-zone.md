Number: 140

| [Energy of a 1D model, full zone](#energy-of-a-1d-model-full-zone) | verdict on given bounds | `rhf1k` |

### Energy of a 1D model, full zone

- **Names in the code:** `rhf1k/1`
- **Meaning:** The infimum of the reduced Hartree–Fock energy per cell of the infinite printed 1D crystal, over states with the period of the lattice, lies between E_low and E_high.
- **Answer:** VERIFIED, REFUTED or UNKNOWN for each of the two bounds. The proof needs a gap at every k; without one the answer is UNKNOWN.
- **Program:** `experiments/rhf1k/check.py`; [how to run it](../experiments/rhf1k/README.md)
- **Our files:** `experiments/rhf1k/check.py`, `experiments/rhf1/check.py`, `experiments/band1/check.py`, `src/chemcert/outward.py`
- **Search, not trusted:** `experiments/rhf1k/make.py`
- **Outside packages:** `python-flint`
- **Proof:** rhf-kgrid-1d.md, [from grid points to a strip](rhf-kgrid-1d.md#3-from-grid-points-to-a-strip) and [the enclosure](rhf-kgrid-1d.md#4-the-enclosure).
- **Read by:** not recorded.
- **Assumptions:** the line "assumes:" of the output: no exchange or correlation, states with the period of the lattice.
