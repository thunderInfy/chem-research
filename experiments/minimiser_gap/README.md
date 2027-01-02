# Constants for the self-consistent minimiser

`evaluate.py` evaluates the bounds of [`notes/minimiser-from-interval.md`](../../notes/minimiser-from-interval.md) for fcc argon, fcc helium and hcp helium, in ball arithmetic. It takes a few seconds of processor time.

    uv run python -I experiments/minimiser_gap/evaluate.py            # print the table
    uv run python -I experiments/minimiser_gap/evaluate.py --write    # and write results.json

Inputs: the two ends of the energy and the bounds of the trial operator in `../gaproute_bands/results/ar-fine-join.json` and `../gaproute/results/{fcc,hcp}.json`. They are taken as given; the program runs no certificate and gives no verdict. The lattice and the pseudopotential are written in `evaluate.py`.

In `results.json` the keys `trial_bottom`, `trial_gap`, `bottom`, `gap` are lower bounds, rounded down. All others are upper bounds, rounded up.

Test: `tests/test_minimiser_gap.py`.

## The review

`reading.md` is the report of one blind review by a different model (Codex, gpt-6.3-astra, effort xhigh, 2 January 2027), unchanged, sha256 `53049e96dcf026ed7cfe1e72a99a25871715a979e2f65e4f628715dc90bf8cee`. It read the note as it was before the repairs. What it covers and what not is in section 8 of the note.

`reading.md.clean.json` is the manifest of that run: the files given to it with their hashes, the model and the sandbox. Left out are the text of the prompt and the name of the account that started it; local paths are shortened. The original has the sha256 `10f201ef56e3cb2428fcddbda43a7a7f237fc308ba5d1b5de3deb8e5093ec8f3`.
