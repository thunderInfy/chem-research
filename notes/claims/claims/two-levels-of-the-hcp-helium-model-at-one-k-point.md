Number: 210

| [Two levels of the hcp helium model at one k-point](#two-levels-of-the-hcp-helium-model-at-one-k-point) | count and interval | `rhfhcp` |

### Two levels of the hcp helium model at one k-point

- **Names in the code:** none; the program is the kind.
- **Meaning:** At one k-point of the hcp helium model with a fixed trial density, exactly two levels lie below a gap, and their sum lies in the interval given. The command `kinetic` proves the bound (3)' for this lattice.
- **Answer:** a count and an interval, with PROVEN or NOT PROVEN. No zone integral and no energy.
- **Program:** `experiments/rhfhcp/kpoint.py`; [three k-points](hcp-helium-kpoint.md#three-k-points-checked)
- **Our files:** `experiments/rhfhcp/kpoint.py`, `experiments/rhfblock/kpoint.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`
- **Can be loaded, not trusted:** `experiments/rhflih/estimate.py`, `experiments/rhfscreen/estimate.py` (the float solver uses them), `experiments/band1/check.py`, `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/check.py`, `experiments/rhf3/make.py`, `src/chemcert/outward.py` (only float functions of the estimates load them)
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **Proof:** hcp-helium-kpoint.md, [(3)' at k = 0](hcp-helium-kpoint.md#3-at-k--0), and the note of the block above.
- **Read by:** the proof of (3)' a second time by a language model of another family, which found no error in the proof or in the values of b. It did not rerun the program. There is no formal proof and no outside reader ([least certain](hcp-helium-kpoint.md#least-certain)).
- **Assumptions:** printed at the start of the output: the model (no exchange or correlation, a pseudopotential, the G = 0 term of the potential set to zero), the density of `rho.json`, and for `check` and `control` that (3)' is taken as given for the listed pairs ([what is proven, given what](hcp-helium-kpoint.md#what-is-proven-given-what)).
