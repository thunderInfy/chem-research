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
