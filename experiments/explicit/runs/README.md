# Runs of the checker for the upper bound

The results, what they rest on and their limits are in section 10 of [`notes/explicit-trial-state.md`](../../../notes/explicit-trial-state.md). Each folder has

| file | what it is |
|---|---|
| `output.txt` | what the checker printed, unchanged; the last lines are the result |
| `certificate.json` | the certificate, unchanged: model, grid, cutoff of the trial vectors, t, and for each orbit k_0, its size and the sha256 of the file with its vectors |
| `provenance.txt` | start, commit of the code, sha256 of the certificate and of the density, unchanged |
| `rows.csv` | one line per orbit, floats rounded to nearest, so no bounds. Written from the log by [`rows.py`](rows.py), which also tests the log: one row per orbit, one key, every checksum right |

The vectors and the logs are not in git, because of their size. We keep them. The logs hold the exact fractions and the density of each cell.

| | fcc-14 | hcp-21-21-13 |
|---|---|---|
| vectors | 104 files, 41.8 MB | 336 files, 680.3 MB |
| log | 2 120 026 bytes, sha256 `4332a631a313534c9bc44e647e3969dd323316e76a1e493444216a7c25ce81a3` | 28 263 897 bytes, sha256 `58de97c1173ce23e3090ec9fa0a31612a63b82c87900dc62e17968c9073ca8bc` |
| density ρ\* | `experiments/rhfpsp/certificates/helium-40.json` | `experiments/rhfhcp/rho.json` |
| CPU time, vectors + checker | 116 s + 371 s | 1346 s + 4929 s (search in two parts: orbits 0 to 31, 105 s; 32 to 335, 1241 s) |
| peak memory, vectors, checker | 137 MB, 236 MB | 213 MB (orbits 32 to 335), 483 MB |
| rows taken from an earlier log | none: 104 of 104 computed in the run | none: 336 of 336 computed in the run |
| commit that made it | `c3eb1ed02fa0afc40bdfcd7874ada9140bfeeae5` | `afb2e5acfeab02b654057b67d4d8a2c5b82d4004` |

**These files belong to an older version of the checker.** The two commits are on the branches of the runs, not on main. On main the same `check.py` and `bound.py`, byte for byte, are at `dbd005d`. `check.py` was repaired after that (sha256 of the repaired file `55c9b2fe26f6c5a6ce7fadf33bd51b6daba9637dfd5771b4b49b46028e89073e`): what it says about a bound changed, not how the bound is computed.
The key covers the source files, so the present version prints another key and other wording, and does not take rows of the old logs. We ran it again on the fcc vectors, with an empty log: the same bound as an exact fraction, and the same result for each orbit. hcp was not run again.

Versions: Python 3.12.15, numpy 2.5.5, scipy 1.18.1 (only to find the vectors), python-flint 0.9.0. One process with `OMP_NUM_THREADS=1`.
The commands, from the top of the repository:

    # fcc-14: the vectors with their certificate, then the bound
    uv run --locked python experiments/explicit/make.py fcc-helium 14 14 14 832 3/2 experiments/rhfpsp/certificates/helium-40.json cache/explicit/fcc-14
    uv run --locked python experiments/explicit/check.py cache/explicit/fcc-14/certificate.json --rho experiments/rhfpsp/certificates/helium-40.json --log cache/explicit/fcc-14.log --resume

    # hcp-21-21-13, the same two steps
    uv run --locked python experiments/explicit/make.py hcp-helium 21 21 13 485 3/4 experiments/rhfhcp/rho.json cache/explicit/hcp-21-21-13
    uv run --locked python experiments/explicit/check.py cache/explicit/hcp-21-21-13/certificate.json --rho experiments/rhfhcp/rho.json --log cache/explicit/hcp-21-21-13.log --resume

With an empty log `--resume` changes nothing. If the run is stopped and resumed, the present version ends with UNKNOWN and code 1, because the bound then rests on the log too. For PROVEN all orbits must be computed in one run.

**To run it again.** The vectors come from a search in floats. On another machine their last bits, and so the hashes, may differ. `make.py` then writes another certificate, which is as good: the checker takes any integers, and the bound may differ in the last digits.
The key in `output.txt` is a hash of the source files, the versions, the certificate and the density; with the commit in `provenance.txt` and the same certificate the key is the same.
