Number: 170

| [Energy of the fcc helium model, full zone](#energy-of-the-fcc-helium-model-full-zone) | verdict on given bounds | `rhfpsp/check.py` |

### Energy of the fcc helium model, full zone

- **Names in the code:** `rhfpsp/1`
- **Meaning:** The infimum of the reduced Hartree–Fock energy per cell of the fcc helium model with a published local pseudopotential, over states with the period of the lattice, lies between E_low and E_high. The Ewald energy and the G → 0 constant are left out.
- **Answer:** VERIFIED, REFUTED or UNKNOWN for each of the two bounds.
- **What it does not say:** It is not the energy of solid helium and is not to be compared with experiment: no exchange or correlation, a pseudopotential fitted for LDA, one atom per fixed fcc cell.
- **Program:** `experiments/rhfpsp/check.py`; [the two full runs](rhf-local-psp.md#the-two-full-runs-checked), 3.1 CPU-hours
- **Our files:** `experiments/rhfpsp/check.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`, `experiments/rhf3k/check.py`, `experiments/rhf3/check.py`, `experiments/band1/check.py`, `src/chemcert/outward.py`
- **Can be loaded, not trusted:** `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/make.py`; only float functions of the estimate load them
- **Search, not trusted:** `experiments/rhfpsp/make.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **What else:** the log of the run, which the final sum reads. Its hashes find accidents, not a forgery. It is not in the repository.
- **Proof:** rhf-local-psp.md, [section 2](rhf-local-psp.md#2-proofs-with-an-infinite-potential), [section 7](rhf-local-psp.md#7-a-checker-for-one-k-point) and [section 8](rhf-local-psp.md#8-the-checker-for-the-energy-per-cell), and the note of the block above.
- **Read by:** language models as second readers; one of them had only the note and the code, one reading was cut off, one was not blind. They found inputs that were accepted falsely, since repaired ([a second reading](rhf-local-psp.md#a-second-reading)). None made the full run. No person has refereed the proofs and nobody has verified them formally.
- **Assumptions:** the constant `ASSUMES`, printed by the program. The main ones: no exchange or correlation, states with the period of the lattice.
- **Not printed:** that the log is trusted; the head of the program says it. The hashes of the program files in the log leave out `src/chemcert/outward.py`, so a run does not notice a change of that file.
