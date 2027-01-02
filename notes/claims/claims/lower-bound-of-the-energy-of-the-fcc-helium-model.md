Number: 180

| [Lower bound of the energy of the fcc helium model](#lower-bound-of-the-energy-of-the-fcc-helium-model) | lower bound | `fcclower` |

### Lower bound of the energy of the fcc helium model

- **Names in the code:** `fcclower/1`
- **Meaning:** The infimum of the reduced Hartree–Fock energy per cell of the fcc helium model with a published local pseudopotential, over states with the period of the lattice and one electron pair per cell, is at least L. The Ewald energy and the G → 0 constant are left out.
- **Answer:** PROVEN with L, if the run computed every result itself; otherwise UNKNOWN. With results from a log it prints L, but as UNKNOWN: it then rests on the log too. If the certificate claims an E_low, a line of its own says VERIFIED or UNKNOWN for that number. It never says REFUTED, since a lower bound alone refutes no lower bound.
- **What it does not say:** nothing about how close L is to the energy: that needs an upper bound, from another program. It is not the energy of solid helium and is not to be compared with experiment.
- **Program:** `experiments/fcclower/check.py`; [the checker and the certificate](fcc-lower-strip.md#4-the-checker-and-the-certificate), [the run](fcc-lower-strip.md#7-the-run-the-lower-end-certified)
- **Our files:** `experiments/fcclower/check.py`, `experiments/rhfpsp/check.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`, `experiments/rhf3k/check.py`, `experiments/rhf3/check.py`, `experiments/band1/check.py`, `src/chemcert/outward.py`
- **Can be loaded, not trusted:** `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/make.py`; only float functions of the estimate load them
- **Search, not trusted:** `experiments/fcclower/make.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **What else:** nothing for a bound with PROVEN. For one with results from the log also that log: **a log that was altered and given fresh checksums is not noticed.**
- **Proof:** fcc-lower-strip.md, [section 2](fcc-lower-strip.md#2-from-the-exact-energy-to-l) and [section 3](fcc-lower-strip.md#3-the-hypotheses-of-the-lemma-for-n--1-and-a-local-potential), with the lemma of [direct-strip.md](direct-strip.md) and the notes of the two blocks above.
- **Read by:** a language model of another family (gpt-6.3-astra, high effort), once, on 31 December 2026, in a clean room: the chain in fcc-lower-strip.md and this program, without three of the files it loads and without running it. It found no way to a false bound in a run that computes everything itself, and one with a forged log. The repairs since then are read by nobody else ([the reading](fcc-lower-strip.md#9-a-reading-by-a-second-model-and-the-repairs)). The lemma of direct-strip.md had two readers before. No person outside the team has read any of it.
- **Assumptions:** the constant `ASSUMES` of `experiments/rhfpsp/check.py`, printed by the program. The main ones: no exchange or correlation, a pseudopotential fitted for LDA, one atom per fixed fcc cell.
- **Not printed:** the hashes of the program files in the log leave out `src/chemcert/outward.py`, as in the block above.
