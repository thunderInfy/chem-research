# The run on hcp helium, grid 21 × 21 × 13

The result, everything it rests on and its limits are in section 11 of [`notes/nband-zone.md`](../../../../notes/nband-zone.md).

| file | what it is |
|---|---|
| `output.txt` | what the checker printed, unchanged. Three calls appended to one file; the last lines are the result |
| `hcp.json` | the certificate, unchanged |
| `provenance.txt` | start, commit of the code, sha256 of the certificate and of the density (`experiments/rhfhcp/rho.json`), unchanged |
| `rows.csv` | one line per task: k, weight, l, ubar and ubar − l in Ry, CPU time. The floats are rounded to nearest, so they are no bounds |
| `rows.py` | writes `rows.csv` from the log and tests the log: 338 rows, one per task, one key, every checksum right |
| `attack.md`, `attack-prompt.md` | a report by a language model of another family that was asked to refute the result, and its prompt. Each has a short header; the text below it is unchanged |

The log, `run.log`, is not in git. We keep it. It has 28 274 335 bytes and the sha256
`56cf5842ad65c3bcc5f9285d8caab4d6ea58b9be654b2ea6a8dfdde8cea38ddc`. It holds the exact fractions and the density of each k-point.

The key in `output.txt` is a hash of the source files, the versions of Python, numpy, scipy and python-flint, the certificate and the density. Commit d435edb
with Python 3.12.15, numpy 2.5.5, scipy 1.18.1 and python-flint 0.9.0 gives this key. To run it again (about 4.4 CPU hours), take the code of
that commit, `hcp.json` from this folder and an empty log. The checker of a later commit gives another key.

    uv run python experiments/rhfnband/check.py hcp.json --rho experiments/rhfhcp/rho.json --log new.log --jobs 2

## What the last call took from the log

The run was made in three calls with one log and one key, all at commit d435edb. The last call printed the interval and PROVEN. It took 4 of its 338
results from the log ("4 of 338 results taken from the log" in `output.txt`) and computed the other 334:

| result | computed by | CPU s |
|---|---|---|
| pair "low" | the first call | 51.097 |
| k 288 | the second call | 48.686 |
| k 289 | the second call | 49.879 |
| k 0 | the second call | 42.439 |
| the other 334: pair "high" and 333 k-points | the last call | 15 531.954 |

So, given the assumptions, the interval rests on the log too: on these four rows being what the program computed in the two earlier calls. The key and the
checksums find damage and mixed runs, not a forgery. The four rows were later computed again with our code, in [the attack](attack.md), and came
out identical [tested].

The checker has been repaired since. It says PROVEN only if every result was computed in the same run; for a run like this one it would give the
interval as UNKNOWN, with exit code 1. The stored output is that of the old version and is unchanged. We have made the run
again in one go, with the repaired checker and an empty log: [`../hcp-21-21-13-one-run`](../hcp-21-21-13-one-run/). It computed all 338 results in 15 538 CPU s and
gives the same interval, as exact fractions, and the same result for each task. `experiments/fcchcp/decide.py` uses that record, not this one.
