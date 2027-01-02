Number: 200

| [Several levels of a helium model at one k-point](#several-levels-of-a-helium-model-at-one-k-point) | count and interval | `rhfblock` |

### Several levels of a helium model at one k-point

- **Names in the code:** none; the program is the kind.
- **Meaning:** At one k-point of the helium model in a simple cubic cell with four atoms, exactly N levels lie below a gap, and the sum of these N levels lies in the interval given.
- **Answer:** a count and an interval, with PROVEN or NOT PROVEN. It is a prototype: no zone integral and no energy.
- **Program:** `experiments/rhfblock/kpoint.py`; [results](rhf-block-kpoint.md#8-results)
- **Our files:** `experiments/rhfblock/kpoint.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`
- **Can be loaded, not trusted:** `experiments/band1/check.py`, `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/check.py`, `experiments/rhf3/make.py`, `src/chemcert/outward.py`; only float functions of the estimate load them
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **Proof:** rhf-block-kpoint.md, sections 2 to 5, from [the count](rhf-block-kpoint.md#2-the-count-block-form-of-7-proven) on.
- **Read by:** a language model from another family, which rederived sections 2 to 4. It found one condition missing from a statement and no error in the results. It could not run the checker. No human outside the team has read the note ([least certain](rhf-block-kpoint.md#9-least-certain)).
- **Assumptions:** the line "ASSUMED:" of the output: (3)' for the listed pairs, proven by `rhfpsp/kpoint.py kinetic`.
