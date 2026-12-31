# Runs of the checker for the lower bound of fcc helium

The result, the parts of the gap and the limits are in sections 7 and 8 of [`notes/fcc-lower-strip.md`](../../../notes/fcc-lower-strip.md); section 9 says why there is a second run. Both runs have the same certificate and print the same bound, −1.4058228752. Each folder has

| file | what it is |
|---|---|
| `output.txt` | what the checker printed, unchanged; the last lines are the result |
| `provenance.txt` | start and end, the key of the log, sha256 of the certificate, of the program files and of the log |
| `rows.csv` | one line per orbit: k, size, l rounded down, Λ rounded up, the three slacks of (S), CPU time. Written from the log by [`rows.py`](rows.py), which also tests the log: the rows are those of the certificate, one key, every checksum right |

The certificate is [`../certificates/helium-26.json`](../certificates/helium-26.json). It claims no energy: the bound is what the checker computes.
The logs are not in git, because each is larger than 20 MB. We keep them. They hold the exact fractions and the density of each orbit.

| | `helium-26`, the first run | `helium-26-fresh` |
|---|---|---|
| `check.py`, sha256 | before the repairs: `59ec1422370014d556e32b485e6fb99167903ce52d30726437d9b9be56199c60` | repaired: `1e0e881ff8b7eacc213fc57ec320a4f373a1f0096e97946e7072af94f255c9a3` |
| commit that made it | `074b2f4`, on the branch of the run; on main the same files, byte for byte, are at `862606e` | `fa0b5cfbaf5f207b43d7ebfdcdc99ce3216d9040`, on the branch of the run; on main the same files are at `1bab0aa` |
| rows taken from an earlier log | **8**: 6 orbits and both pairs (a, b), from our pilot | **0** |
| progress lines in `output.txt` | 505, for 511 orbits | 513: 511 orbits and 2 pairs |
| log | 23,267,221 bytes, 513 lines, sha256 `d2b87f84efb430709f419e3c05de02f17f696479680ca63560c6725ce12cc671` | 23,267,243 bytes, 513 lines, sha256 `7435fe291f88642df1d332a4748c9c43eba210ab994f45323ffadbc4f7fb68f8` |
| CPU time, the sum over the log | 5134 s = 1.43 h: 4903 s for the orbits (mean 9.60, largest 16.44), 231 s for the pairs | 5192 s = 1.44 h: 4963 s for the orbits (mean 9.71, largest 16.24), 229 s for the pairs |
| time on the clock | 2 h 59 min, without the pilot | 2 h 28 min |
| peak memory | 2.47 GB, in the pairs, which the pilot ran; the run itself stayed below 0.40 GB | 2.47 GB |

All 511 rows of the two tables have the same l, Λ (15 decimals) and slacks (6 decimals).
The first record stays as it was made. The comparison of fcc with hcp (`experiments/fcchcp/decide.py`) uses the fresh one. With today's checker its log would not be used, because the key is another, and a run with results from a log ends with UNKNOWN.
The `output.txt` of the first run leaves out only the report of `time` that followed it.

Versions, both runs: Python 3.12.15, numpy 2.5.5, python-flint 0.9.0, FLINT 3.6.0, scipy 1.18.1 (only to find trial vectors). One process with `OMP_NUM_THREADS=1`, nice 10, on a shared machine.
The commands, from the top of the repository, with a LOG that does not exist yet and a FOLDER that does:

    OMP_NUM_THREADS=1 nice -n 10 uv run experiments/fcclower/check.py run experiments/fcclower/certificates/helium-26.json LOG
    python3 experiments/fcclower/runs/rows.py experiments/fcclower/certificates/helium-26.json LOG FOLDER

**To run it again.** The first command makes the log again. The trial vectors come from a search in floats, so on another machine the last digits of l and Λ, the size of the log and its hash can differ. The key does not: it is a hash of the model, the proof without its orbits and the program files.
A run that was stopped goes on from its log, but then it ends with UNKNOWN and exit code 1. PROVEN and exit code 0 need one run that computes everything.
