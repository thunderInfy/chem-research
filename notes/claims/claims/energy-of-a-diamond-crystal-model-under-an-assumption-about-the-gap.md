Number: 300

| [Energy of a diamond crystal model under an assumption about the gap](#energy-of-a-diamond-crystal-model-under-an-assumption-about-the-gap) | interval under an assumption | `diamond_energy/energy.py` |

### Energy of a diamond crystal model under an assumption about the gap

A model of another family has read this; no person outside the team has.

- **Names in the code:** none; the program is the kind.
- **Meaning:** The infimum E of the electronic energy per primitive cell of one model of diamond lies in the printed interval, in Ry, **if λ₅(H(k)) ≥ β' for all k, which this program ASSUMES**; it prints this next to the interval. The model is that of the block above: reduced (restricted) Hartree–Fock WITHOUT exchange and without correlation, GTH-PADE-q4 pseudopotential, a = 3.566810 Å, two atoms and 8 electrons per cell, over states with the period of the lattice and in the limit of the full zone. In E the G = 0 coefficients of the Hartree potential and of the local ionic potential are set to zero.
- **Answer:** an interval, its decimals rounded outwards, with the ends as exact fractions in the record; or UNKNOWN with the hypothesis and the number that failed. It never says that a stated energy is wrong.
- **What it does not say:** Nothing about real diamond. E is not the total energy: the ion-ion (Ewald) energy and the finite G = 0 constant of the local pseudopotential are left out.
- **Program:** `experiments/diamond_energy/energy.py`; we give no interval from it alone, only from [`join.py`](#one-diamond-crystal-model-energy-interval-with-the-gap-proved)
- **Our files:** `experiments/diamond_energy/energy.py`, `experiments/diamond_energy/columns.py`, `experiments/diamond_gap/diamond_model.py`, `experiments/diamond_projectors/bounds.py`, `experiments/gaproute_bands/energy.py`, `experiments/gaproute_bands/taylor.py`, `experiments/gaproute_bands/gap_model.py`, `experiments/gaproute_projectors/bounds.py`, `experiments/gaproute/check.py`, `experiments/gaproute/core.py`
- **Search, not trusted:** `experiments/diamond_energy/make_trial.py`
- **Outside packages:** `python-flint`, `numpy`
- **What else:** a trial file, which is not in the repository; [the commands that make it](../experiments/diamond_energy/README.md#trial-file).
- **Proof:** Propositions 1 and 3 of [gap-route-general.md](gap-route-general.md); Theorem 2 of [the projector note for diamond](gap-route-projectors-diamond.md); [Lemmas D1 and D3](gap-route-diamond-symmetry.md); [what changes from argon to diamond](../experiments/diamond_energy/PROOFS.md); and for the rest [the argon proofs](../experiments/gaproute_bands/PROOFS.md).
- **Read by:** us, and a model of another family, once, blind, as said in [the next block](#one-diamond-crystal-model-energy-interval-with-the-gap-proved). No person outside the team has read any of it.
- **Assumptions:** printed: λ₅(H(k)) ≥ β' for all k. The others are in the [README](../experiments/diamond_energy/README.md#what-the-interval-rests-on).
- **Not printed:** the assumptions about the arithmetic, and that the wedges with their images cover the zone, which [`wedges.py`](../experiments/gaproute/wedges.py) certifies in exact arithmetic.
