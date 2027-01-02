Number: 190

| [Lowest level of the fcc helium model at one k-point](#lowest-level-of-the-fcc-helium-model-at-one-k-point) | interval | `rhfpsp/kpoint.py` |

### Lowest level of the fcc helium model at one k-point

- **Names in the code:** none; the program is the kind.
- **Meaning:** At one k-point, the lowest level of the fcc helium model with a fixed trial density lies in the interval given, and at most one level lies below the number nu. The command `kinetic` proves the kinetic-energy bound (3)' that this needs.
- **Answer:** an interval, with PROVEN or NOT PROVEN.
- **Program:** `experiments/rhfpsp/kpoint.py`; [section 7 of the note](rhf-local-psp.md#7-a-checker-for-one-k-point)
- **Our files:** `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`
- **Can be loaded, not trusted:** `experiments/band1/check.py`, `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/check.py`, `experiments/rhf3/make.py`, `src/chemcert/outward.py`; only float functions of the estimate load them
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **Proof:** rhf-local-psp.md, [section 2](rhf-local-psp.md#2-proofs-with-an-infinite-potential) and [section 7](rhf-local-psp.md#7-a-checker-for-one-k-point).
- **Read by:** as in the block above.
- **Assumptions:** the line "ASSUMED:" of the output: `check` takes (3)' as given for the listed pairs (a, b); `kinetic` proves it.
- **Printed too strongly:** "sum |W_G|" is shown rounded up, like an upper bound, but it is the sum of the rounded coefficients. The sum plus the printed delta is an upper bound, for the coefficients up to the cutoff. The proof uses the sum for the rounded operator only, where it is exact.
