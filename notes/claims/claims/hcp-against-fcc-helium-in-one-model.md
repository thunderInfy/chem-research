Number: 240

| [hcp against fcc helium in one model](#hcp-against-fcc-helium-in-one-model) | verdict | `fcchcp/decide.py` |

### hcp against fcc helium in one model

- **Names in the code:** none; the program is the kind.
- **Meaning:** With the ion-ion energy included, the energy per atom of the hcp helium model lies below that of the fcc helium model by at least D. Both are infima of the reduced Hartree–Fock energy over states with the period of the lattice, in the limit of the full zone. The number of electrons is fixed only in the mean over k. So each of the two lower ends needs one number μ, the same for all k, with exactly N levels of H_k below it (N = 1 for fcc, 2 for hcp). That is a hypothesis, and a program checks it; the upper ends do not need it ([theorems.md](theorems.md), "One μ for all k").
- **Answer:** VERIFIED with D rounded down, or UNKNOWN. It never says REFUTED. Next to it stands the other side, an upper end M of E_fcc − E_hcp per atom: after VERIFIED, by how much hcp is lower at most; after UNKNOWN it holds with either sign.
- **What it does not say:** It is a statement about this model: no exchange, no correlation, no zero-point motion, ideal c/a, one density. Each of these may be far larger than the difference; we have no estimate for each here. It does not say which structure helium has.
- **Program:** `experiments/fcchcp/decide.py`; [the result](ion-ion.md#62-the-decision)
- **Our files:** `experiments/fcchcp/decide.py`, `experiments/fcchcp/ion_balls.py`, `src/chemcert/__init__.py`, `src/chemcert/ewald.py`, `src/chemcert/source.py`
- **Outside packages:** `python-flint`
- **What else:** the records of four runs: a lower and an upper end for each crystal. That the committed checkers made them is trusted; their SHA-256 is compared with the values written in the program. The runs are not repeated.
- **Proof:** [ion-ion.md](ion-ion.md), sections 1 to 4, for the ion-ion energy and what cancels. For the ends of the electrons, the proofs of the blocks [fcc, lower bound](#lower-bound-of-the-energy-of-the-fcc-helium-model), [upper bound](#upper-bound-of-the-energy-of-a-helium-crystal-model-full-zone) and, for the other side only, [hcp](#energy-of-the-hcp-helium-model-full-zone).
- **Read by:** a second model, with only the files given: the note, the two programs and `ewald.py`. It found no way to a false VERIFIED. It had no python-flint, so it ran our code with its own interval arithmetic, and it took the four bounds on the electrons as given. Other second models read the fcc lower checker and the explicit upper checker, also with only the files given, and found no way to a false bound in a fresh run; both found defects in how old log rows are reused. Both checkers are repaired, and the fcc lower run was made again with the repaired one. A reading is not an independent implementation of the whole ([ion-ion.md, section 6.3](ion-ion.md#63-who-has-read-it)).
- **Assumptions:** those of the three programs behind the ends and those of the ion-ion energy; all are printed.
- **Not printed:** that the logs of the four runs are not in the repository, so that a reader sees only their outputs. No result in them came from an earlier log: the outputs say so, and for the two lower ends `decide.py` reads that line and refuses a record with results from a log. That the four bounds are about the same electronic problem is our identification from the descriptions; the output of the fcc lower run does not itself say that the ion-ion energy is excluded, the form of the potential or the units of C1 and C2.
