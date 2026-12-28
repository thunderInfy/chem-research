# ignition1: ignition delay of n-heptane with reverse or forward rates from thermo

How much does the ignition delay of LLNL n-heptane 3.1 change if its printed reverse rates (`REV`) are replaced by
kf/Kc of its own thermo file, or its forward rates by kr*Kc? Method, results and limits:
[notes/ignition-delay.md](../../notes/ignition-delay.md).
These are ordinary Cantera simulations. Nothing here is certified.

| File | What it does |
|---|---|
| `variants.py` | converts the mechanism, builds the variants, prints the checks on them and the very fast rates |
| `run.py` | runs the reactor, one JSON file per run in `out/ignition1/` (git-ignored); finished runs are skipped |
| `singles.py` | swaps each entry of a variant alone, to find the ones that move the delay; prints their rates |
| `table.py` | writes `results.csv` from the runs and prints the tables of the note |
| `plot.py` | draws `delay.png` from `results.csv` |

In B10, B2, C, D and E the reverse rates are replaced; B10f and Cf have the entries of B10 and C, with the forward
rates replaced.

`results.csv` has times in s. Its label column is empty for the grid, `tight` for tolerances 100 times smaller, and
`dense` for the solver without a preconditioner. `singles.csv` lists every single swap that changes the delay by 0.02 %
or more; `singles.py show` keeps the rows of lists that were not run on this machine. The mechanism and thermo files
come from LLNL (URLs and sha256 in `tools/fetch.py`) and are not in this repository. Neither is the converted file,
`cache/ignition1.yaml`.

One point of the plot, 825 K and 13.5 atm (about 20 s each, most of it reading the mechanism):

```sh
python3 -I tools/fetch.py
uv run experiments/ignition1/run.py one --variant A --T 825 --atm 13.5
uv run experiments/ignition1/run.py one --variant B10 --T 825 --atm 13.5
```

Everything, with 2 processes:

```sh
uv run experiments/ignition1/variants.py          # 20 s
uv run experiments/ignition1/run.py grid          # 290 runs, 8 minutes
uv run experiments/ignition1/run.py extra         # variant E, 2 minutes
uv run experiments/ignition1/run.py forward       # B10f and Cf, 4 minutes
uv run experiments/ignition1/run.py groups        # B10 and B10f with and without the entries that matter, 25 minutes
uv run experiments/ignition1/run.py checks        # tolerances, solver, end states, 4 minutes
uv run experiments/ignition1/singles.py run B10 825 13.5      # 3 to 4 minutes; also 1100 13.5, 875 41, 1225 41
uv run experiments/ignition1/singles.py run B10f 825 13.5     # the same four, and 900 13.5, 950 41
uv run experiments/ignition1/singles.py show
uv run experiments/ignition1/table.py
uv run experiments/ignition1/plot.py
```

`tests/test_ignition1.py` tests the builder on a made-up mechanism with reverse rates computed by hand. The merge check
does not run the simulations.
