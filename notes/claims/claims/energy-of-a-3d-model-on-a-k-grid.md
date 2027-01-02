Number: 150

| [Energy of a 3D model on a k-grid](#energy-of-a-3d-model-on-a-k-grid) | verdict on given bounds | `rhf3` |

### Energy of a 3D model on a k-grid

- **Names in the code:** `rhf3/1`, `rhf-3d`
- **Meaning:** The minimum of the reduced Hartree–Fock energy of the printed fcc model crystal, on the k-grid of the certificate, lies between E_low and E_high.
- **Answer:** VERIFIED, REFUTED or UNKNOWN for each of the two bounds.
- **Program:** `experiments/rhf3/check.py`; [how to run it](../experiments/rhf3/README.md)
- **Our files:** `experiments/rhf3/check.py`, `experiments/band1/check.py`, `src/chemcert/outward.py`
- **Search, not trusted:** `experiments/rhf3/make.py`
- **Outside packages:** `python-flint`
- **Proof:** [rhf-3d.md, section 3](rhf-3d.md#3-proof).
- **Read by:** not recorded in that note. [rhf-local-psp.md](rhf-local-psp.md) says that language models have read the proofs of the 3D note as second readers, that no person has refereed them and that nobody has verified them formally.
- **Assumptions:** the line "assumes:" of the output. The main one: this k-grid only. It is a model crystal, not a material.
