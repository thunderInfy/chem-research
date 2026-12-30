# Rows of the survey, computed again by another model

Three runs: the 55 rows of the author table (`recompute.csv`), and [two later ones](#two-later-runs-seven-rows-of-creck) for seven rows of CRECK that are
not in that table (`recompute2.csv`, `recompute3.csv`).

## The first run: the rows of the author table

The 55 rows of [author-table.md](../../../notes/author-table.md) (above 10 k_lim), recomputed from the raw mechanism files by
**gpt-6.3-astra, reasoning effort high, on 30 December 2026**. It wrote its own programs, in floating point with the Python standard
library. It is a comparison, not a certificate.

What it was given: a working folder with `recompute_rows.csv` and the 25 raw files that the rows name, and the text of `brief_recompute.md` inside
a short standard prompt (work in this folder only, the list of files, what to write). Our ratios, our code and this repository were not in the
folder. Web search was off. The network was not cut, but none of its 13 logged tool calls used it or named a path outside the folder.

What it could know all the same:

- The rows were in the order of our table at that time, by our ratio at the witness, largest first in each part. The order carries information, the
  numbers were not there. The brief also says that large ratios are possible.
- The formulas, the constants, the form of k_lim, the temperatures, the pressures, the files, the use of the first of repeated cards and
  the rule for the efficiency of N2 were given. An error in one of these would be in both computations.

| File | sha256 | |
| --- | --- | --- |
| `recompute_rows.csv` | `260ade53d122c9361bed7f8c7c39dd8dcdff4543a5a9a75335b222f4f00905bd` | given: line, direction, T1 (of the witness), T2 (1000 K), P; its lines end in CR LF |
| `brief_recompute.md` | `93abe11dfe9672365ad1a574701d51c1a3f23792c4f9696427cd13e4c47d7988` | given: the instructions |
| `recompute.csv` | `40165db8dec730178595f1baf1a520bc0a081d8bcf01f1fddec7b7bc8f2cdabf` | its result; `id` joins it to the rows |
| `compute.py` | `32f46a68ad80cae9eafeb93bfe9c7af9a4fd83af74661860f9869d9fb8e5a220` | its program; writes `recompute.csv` |
| `audit.py` | `79b5ab821a0b79c551b03d87db70e08f1accd913fca1cc09a7690bd12759ef60` | its helper, imported by `compute.py` |
| `inspect_rows.py` | `9535151f00b57b5affb64fce2f41e8f1acf2cd1843bd353caa3184c38f0c06b6` | its helper, imported by `audit.py` |
| `manual_checks.py` | `263137822c283e366ecbf2a24baf5f39be9910d0ac92e903e423a066ede69830` | its separate check of rows 9 and 30 |
| `recompute.csv.clean.json` | | the record of the run: model, effort, sha256 of every input file, number of tool calls |

All files in this table are unchanged copies. The record is the published form, in which local paths are replaced; it names another folder for the result, where it was
first saved. Some remarks in the column `note` of the result are fixed text in `compute.py` for one `id` (for example "independent check matched"),
not something that the program finds out.

The raw files are not in the repository, because no licence clearly allows us to pass them on. [data/inputs.toml](../../../data/inputs.toml) has the address and sha256 of each.

## Compare the first run, and run it again

    uv run --locked python experiments/survey1/compare_recompute.py            # from the committed files alone
    python3 -I tools/fetch.py                                                  # the raw files, into cache/
    uv run --locked python experiments/survey1/compare_recompute.py --rerun    # also runs compute.py and manual_checks.py

The last one copies the rows and the raw files into a new folder, after checking them against the sha256 in the record, runs the two programs there and
compares the new `recompute.csv` with the committed one byte for byte. On 30 December 2026 it was the same on our machine; another
mathematical library could change a last digit.

The comparison joins by mechanism, line and direction, because the table is in another order now. `tests/test_recompute.py` makes it in every test run.
The result is in [author-table.md](../../../notes/author-table.md#recomputed-by-a-second-program).

## Two later runs: seven rows of CRECK

Also by **gpt-6.3-astra, reasoning effort high, on 30 December 2026**, in floating point, each in a new folder with its rows and the three raw CRECK files:

- `recompute2.csv`: seven reverse rates at 300 and 500 K, 5 tool calls;
- `recompute3.csv`: the first of these rows (line 2770) at 1000 and 500 K, 5 tool calls. Its 500 K numbers are those of `recompute2.csv`, digit for digit.

Web search was off and the network was not cut. No call named a path outside the folder (this is in the records) or used the network (this is from our audit
of the logs, which are not in the repository).

Why they were made: in each of these rows a species has several transport entries that differ, and nothing in the file says which one counts. So the rows are outside the
55 of the first run. The program was told to compute k_lim for every choice of sigma and eps among the entries of the two reactants, and to give the smallest and the largest,
with the ratios that belong to them.

What was given all the same: the formulas, the constants, the lines, the directions, the temperatures, and the use of the first of repeated thermo cards. An error in one of
these would be in both computations, theirs and ours. The instructions also say that large ratios are possible, and so are small ones.

| File | sha256 | |
| --- | --- | --- |
| `recompute2_rows.csv` | `5536637d1b22a314008e0e6e4d0941a9cc0460fdde4ab201ce56d02eff6a263d` | given: line, direction, T1 (300 K), T2 (500 K) |
| `brief_recompute2.md` | `c6ee221e812a0fdd17cee6c4889ee3d1352946e487e8e6b1a9ef7ef6c64fec0a` | given: the instructions |
| `recompute2.csv` | `dea9ac53b97a5d582b648d00eaab72c2ce6343a0aea87a5454ddb62b0e82930f` | its result; `id` joins it to the rows |
| `recompute2.csv.clean.json` | `faff2dfb5de85bcb4930c2ef5cdac6efbc30520e7f55110a75ad7eae25673749` | the record of the run |
| `recompute3_rows.csv` | `e6742e61744516e917418fca3a795b0bb77f572a345ff779cbb38bee7002edf1` | given: line, direction, T1 (1000 K), T2 (500 K) |
| `brief_recompute3.md` | `4a010698c070aaa49d8912094f123cc6fc4df6577b4a5da94388a1f91855289a` | given: the instructions |
| `recompute3.csv` | `c309c51bb7cda762e1b8a569805b394d96d68f453966f29d86f665ed32784804` | its result |
| `recompute3.csv.clean.json` | `729b3da73cd29aa154172730613bc9e7ed448e8e7f39ffa74f0e0b58c4805121` | the record of the run |

These are unchanged copies too, and the records are again the published form.

**The programs of these two runs are not in the repository.** They exist only in the logs of the runs, so unlike the first run these two cannot be run again from here.

**The comparison with our certificates is not here yet.** It comes with the next rerun of the survey. Until then these files say nothing about agreement with our numbers.
`tests/test_recompute.py` only checks that the files are those of the runs, and that the raw files were those of the author table.
