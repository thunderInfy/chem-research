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

## Swapped rates that are too fast

New bimolecular rates above 1e15 cm3/(mol s) and unimolecular ones above 1e16 1/s from 500 to 2000 K. `variants.py`
prints them. Each is given at the temperature where the new rate is largest, with the printed rate there.

B10, reverse rates (all bimolecular):

| Line | Reaction | Printed kr | kf/Kc | At T / K |
|---|---|---|---|---|
| 1323 | C3H4-P = C2H + CH3 | 2.3e14 | 1.6e23 | 500 |
| 1841 | C4H6 = C2H3 + C2H3 | 1.3e13 | 4.5e19 | 500 |
| 2573 | IC4H9O2 + C2H4 = IC4H9O2H + C2H3 | 6.4e6 | 5.1e18 | 500 |
| 2253 | SC3H5CO = C3H5-S + CO | 2.4e8 | 2.9e17 | 500 |
| 1026 | CH3OCHO = CH3 + OCHO | 1.0e13 | 9.1e16 | 500 |
| 3586 | C6H12-3 = CH3 + C5H91-3 | 1.0e13 | 1.3e15 | 500 |

Ten more entries, swapped only in C, D and E, are at 1.1e15 to 3.3e15, but there the printed rate is within 6 % of that.

B10f, forward rates (bimolecular, except 1513):

| Line | Reaction | Printed kf | kr·Kc | At T / K |
|---|---|---|---|---|
| 1363 | C3H4-A + HO2 = C2H4 + CO + OH | 7.6e5 | 3.1e26 | 500 |
| 1329 | C3H4-P + HO2 = C2H4 + CO + OH | 1.5e4 | 2.9e25 | 500 |
| 1357 | C3H3 + O2 = CH2CO + HCO | 1.7e9 | 1.1e23 | 500 |
| 1831 | C4H71-3 + C2H5O2 = C4H7O + C2H5O | 1.3e13 | 2.6e19 | 500 |
| 1835 | NC3H7O2 + C4H71-3 = NC3H7O + C4H7O | 1.3e13 | 9.4e18 | 500 |
| 1833 | IC3H7O2 + C4H71-3 = IC3H7O + C4H7O | 1.3e13 | 1.4e18 | 500 |
| 1355 | C3H3 + OH = C3H2 + H2O | 1.0e13 | 1.2e18 | 500 |
| 4188 | C2H5COC2H3 + OH = PC2H4COC2H3 + H2O | 8.1e12 | 1.2e17 | 2000 |
| 1353 | C3H3 + O = CH2O + C2H | 1.0e13 | 1.9e16 | 500 |
| 704 | CH + CH2O = H + CH2CO | 1.6e14 | 1.2e16 | 500 |
| 2753 | IC4H8 + HO2 = IC4H8O + OH | 1.9e6 | 5.0e15 | 500 |
| 1829 | C2H3 + C4H71-3 = C2H4 + C4H6 | 4.0e12 | 1.9e15 | 500 |
| 4194 | C2H5COC2H3 + HO2 = PC2H4COC2H3 + H2O2 | 9.8e10 | 1.3e15 | 2000 |
| 1513 | C3H6OOH2-2 = CH3COCH3 + OH (1/s) | 2.0e14 | 2.3e19 | 500 |

One more, H2O2 + OH = H2O + HO2 (lines 208 and 211) in Cf, is at 1.02e15 at 2000 K, where the printed rate is 1.04e15.
