Number: 160

| [Energy of a 3D model, full zone](#energy-of-a-3d-model-full-zone) | verdict on given bounds | `rhf3k` |

### Energy of a 3D model, full zone

- **Names in the code:** `rhf3k/1`
- **Meaning:** The infimum of the reduced Hartree–Fock energy per cell of the infinite printed fcc model crystal, over states with the period of the lattice, lies between E_low and E_high.
- **Answer:** VERIFIED, REFUTED or UNKNOWN for each of the two bounds. The proof needs a gap at every k.
- **Program:** `experiments/rhf3k/check.py`; [how to run it](../experiments/rhf3k/README.md)
- **Our files:** `experiments/rhf3k/check.py`, `experiments/rhf3/check.py`, `experiments/band1/check.py`, `src/chemcert/outward.py`
- **Search, not trusted:** `experiments/rhf3k/make.py`
- **Outside packages:** `python-flint`
- **Proof:** rhf-kgrid-3d.md, [section 3](rhf-kgrid-3d.md#3-the-proof) and [the additions for the checker](rhf-kgrid-3d.md#additions-for-the-checker).
- **Read by:** sections 1 to 3 of the note have had a second reader, who found no error. The additions were read separately, line by line and together with the checker, again with no error found. These readings were done within the team; there has been no outside review. [rhf-local-psp.md](rhf-local-psp.md) says that language models have read this note.
- **Assumptions:** the line "assumes:" of the output: no exchange or correlation, states with the period of the lattice, a model crystal.
