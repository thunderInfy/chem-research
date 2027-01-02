Number: 230

| [Upper bound of the energy of a helium crystal model, full zone](#upper-bound-of-the-energy-of-a-helium-crystal-model-full-zone) | upper bound | `explicit` |

### Upper bound of the energy of a helium crystal model, full zone

- **Names in the code:** `explicit-upper/1` (the format), with the models `fcc-helium` and `hcp-helium`
- **Meaning:** The infimum of the reduced Hartree–Fock energy per cell of the fcc or the hcp helium model, over states with the period of the lattice and in the limit of the full zone, is at most the number given. The Ewald energy and the G → 0 constant are left out.
- **Answer:** an upper bound with PROVEN, if the run computed every orbit itself; otherwise UNKNOWN. With results from a log it prints the number, but as UNKNOWN: it then rests on the log too.
- **What it does not say:** There is no lower bound and nothing about a spectrum. It is not a total energy and not the energy of solid helium.
- **Program:** `experiments/explicit/check.py`; [the runs](explicit-trial-state.md#10-step-a-done-the-certified-upper-bounds-certified)
- **Our files:** `experiments/explicit/check.py`, `experiments/explicit/bound.py`, `experiments/rhfnband/load.py`, `experiments/rhfnband/crystal.py`, `experiments/rhfnband/zone.py`, `experiments/rhfhcp/kpoint.py`, `experiments/rhfblock/kpoint.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`
- **Can be loaded, not trusted:** `experiments/rhflih/estimate.py`, `experiments/rhfscreen/estimate.py`; only the float solver uses them
- **Search, not trusted:** `experiments/explicit/make.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **What else:** nothing for a bound with PROVEN. For one with results from the log also that log: **a log that was altered and given fresh checksums is not noticed.**
- **Proof:** explicit-trial-state.md, [sections 1 to 4](explicit-trial-state.md#1-setting).
- **Read by:** a language model of another family (gpt-6.3-astra, high effort), once, on 30 December 2026, in a clean room: the proof and the program, without the files for the potential and the symmetry. It found no way to a false bound in a run that computes every orbit itself, and one with a forged log. The repairs since then are read by nobody else ([the reading](explicit-trial-state.md#103-what-it-rests-on-cost-and-limits)).
- **Assumptions:** the constant `ASSUMES`, printed by the program: the model, theorem 3 of the note, and, if results are taken from a log, that this program computed them.
