Number: 220

| [Energy of the hcp helium model, full zone](#energy-of-the-hcp-helium-model-full-zone) | interval | `rhfnband` |

### Energy of the hcp helium model, full zone

- **Names in the code:** `hcp-helium`
- **Meaning:** The reduced Hartree–Fock energy per cell of the hcp helium model with two coupled bands, for states with the period of the lattice and in the limit of the full zone, lies in the interval given. The Ewald energy and the G → 0 constant are left out.
- **Answer:** an interval with PROVEN, if the run computed every pair (a, b) and every k-point itself; otherwise UNKNOWN. With results from a log it prints the interval, but as UNKNOWN: it then rests on the log too.
- **What it does not say:** It is not a total energy, not the energy of solid helium, and not to be compared with experiment.
- **Program:** `experiments/rhfnband/check.py`; [how it was run](nband-zone.md#114-how-it-was-run), 4.3 CPU-hours in one go
- **Our files:** `experiments/rhfnband/check.py`, `experiments/rhfnband/load.py`, `experiments/rhfnband/crystal.py`, `experiments/rhfnband/strip.py`, `experiments/rhfnband/zone.py`, `experiments/rhfhcp/kpoint.py`, `experiments/rhfblock/kpoint.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`
- **Can be loaded, not trusted:** `experiments/rhflih/estimate.py`, `experiments/rhfscreen/estimate.py`; only the float solver uses them
- **Search, not trusted:** `experiments/rhfnband/make.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **What else:** nothing for an interval with PROVEN. For one with results from a log also that log: **a log that was altered and given fresh checksums is not noticed.** The record we use is a run of 31 December 2026 that computed all 338 results itself, in 4.3 CPU-hours. An older run, whose record we keep, took 4 of its 338 results from the log of two earlier calls and still printed PROVEN; the program would now answer UNKNOWN for it. Both give the same interval ([how it was run](nband-zone.md#114-how-it-was-run)).
- **Proof:** nband-zone.md: [the strip](nband-zone.md#6-the-strip), [the sum](nband-zone.md#8-the-sum), [what a checker must enforce](nband-zone.md#9-what-a-checker-must-enforce).
- **Read by:** a language model of another family, "sound with corrections"; for the strip and the list of tests it was only partly blind. Nobody else has read the corrections ([section 10](nband-zone.md#10-open-and-least-certain)). A language model of that family also tried to refute the result. It found no false bound, but recomputed only 4 of the 338 rows of the log of the older run ([the attack](nband-zone.md#116-the-attack)). We have computed all 338 again, with our own program; nobody else has.
- **Assumptions:** the constant `ASSUMES`, printed by the program. The main ones: the theorem (Z27) of the note, and that every logged result was computed by this program.
- **Not printed:** nothing that we know of. The crystal, the potential and the two constants left out are printed since 29 December 2026; the output of the older run does not have them ([what it rests on](nband-zone.md#112-what-it-rests-on)).
