# Constants for the self-consistent minimiser

`evaluate.py` evaluates the bounds of [`notes/minimiser-from-interval.md`](../../notes/minimiser-from-interval.md) for fcc argon, fcc helium and hcp helium, in ball arithmetic. It takes a few seconds of processor time.

    uv run python -I experiments/minimiser_gap/evaluate.py            # print the table
    uv run python -I experiments/minimiser_gap/evaluate.py --write    # and write results.json

Inputs: the two ends of the energy and the bounds of the trial operator in `../gaproute_bands/results/ar-fine-join.json` and `../gaproute/results/{fcc,hcp}.json`. They are taken as given; the program runs no certificate and gives no verdict. The lattice and the pseudopotential are written in `evaluate.py`.

In `results.json` the keys `trial_bottom`, `trial_gap`, `bottom`, `gap` are lower bounds, rounded down. All others are upper bounds, rounded up.

Test: `tests/test_minimiser_gap.py`.
