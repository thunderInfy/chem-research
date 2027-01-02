Number: 130

| [Energy of a 1D model on a k-grid](#energy-of-a-1d-model-on-a-k-grid) | verdict on given bounds | `rhf1` |

### Energy of a 1D model on a k-grid

- **Names in the code:** `rhf1/1`, `rhf-1d`
- **Meaning:** The minimum of the reduced Hartree–Fock energy of the printed 1D model, on the k-grid of the certificate, lies between E_low and E_high.
- **Answer:** VERIFIED, REFUTED or UNKNOWN for each of the two bounds.
- **Program:** `experiments/rhf1/check.py`; [how to run it](../experiments/rhf1/README.md)
- **Our files:** `experiments/rhf1/check.py`, `experiments/band1/check.py`, `src/chemcert/outward.py`
- **Search, not trusted:** `experiments/rhf1/make.py`
- **Outside packages:** `python-flint`
- **Proof:** [rhf-1d.md, section 2](rhf-1d.md#2-bounds-and-proof).
- **Read by:** not recorded.
- **Assumptions:** the line "assumes:" of the output. The main one: this k-grid only, so nothing is said about the error of the grid.
