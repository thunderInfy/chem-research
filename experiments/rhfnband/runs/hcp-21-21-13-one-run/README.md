# The run on hcp helium in one go, grid 21 × 21 × 13

This is the record that [`experiments/fcchcp/decide.py`](../../../fcchcp/decide.py) uses. It repeats the run in [`../hcp-21-21-13`](../hcp-21-21-13/), with the same certificate and
density, the repaired checker and an empty log. Nothing was taken from a log: 338 of 338 results, 2 pairs and 336 k-points, were computed in this one run. The interval
is the same [certified]:

    -2.81189987 <= E <= -2.81131410 Ry per cell of two atoms

What it means, everything it rests on and its limits are in section 11 of [`notes/nband-zone.md`](../../../../notes/nband-zone.md).

| file | what it is |
|---|---|
| `output.txt` | what the checker printed, unchanged |
| `provenance.txt` | start and end with the exit code, sha256 of `check.py`, of the certificate and of the density, unchanged |
| `rows.csv` | one line per task: k, weight, l, ubar and ubar − l in Ry, CPU time. The floats are rounded to nearest, so they are no bounds |
| `rows.py` | writes `rows.csv` from the log and tests the log: 338 rows, one per task, one key, every checksum right. With the older log too it compares every result |

The certificate is not copied: it is `../hcp-21-21-13/hcp.json`. The files that went in, by sha256:

| file | sha256 |
|---|---|
| `experiments/rhfnband/check.py` | `de60105dfb6ab8e8f84eba96f718df0b9f569dd418a901eca857a8aa93229f10` |
| `experiments/rhfnband/runs/hcp-21-21-13/hcp.json` | `028f3e66d66e46efdf4501839399f34f12a630cd1541be93908b642c542f18fa` |
| `experiments/rhfhcp/rho.json` | `b233f51eef5a003adbf9ac0657b4ceeaaa75fda2f1c0cf0e79dd0821a20a8ba8` |

The key is `3f03a1022e1b00669350d7cc61ebdcbb63ceb792cda5e464df31dcfabba1cc4b`, a hash of the source files, the versions, the certificate and the density. The versions
were Python 3.12.15, numpy 2.5.5, scipy 1.18.1 and python-flint 0.9.0. The sources at commit 6329032 of the main branch give this key; `tests/test_decide.py` checks that.

The log, `run.log`, is not in git. We keep it. It has 28 274 504 bytes and the sha256
`615a03dde7b78203d5e4676e44a4d74380da965becc19e24b1c9cf8dbb128a93`.

It took 15 537.672 CPU s (4.3 CPU hours), the sum over the tasks, with one process and one thread, from 2026-12-31 06:45:59 UTC to 2026-12-31 13:46:33 UTC on a shared machine. To run it again, from the
root of the repository and with a log that does not exist yet:

    uv run python experiments/rhfnband/check.py experiments/rhfnband/runs/hcp-21-21-13/hcp.json --rho experiments/rhfhcp/rho.json --log new.log --jobs 1

An interrupted run has to start again with a new log. If it takes results from a log, the checker answers UNKNOWN.

## Against the older run

[tested], with `python3 rows.py run.log older.log`, which uses exact fractions, and with `tests/test_rhfnband_hcp_run.py`:

- Both ends of the interval are the same exact fractions.
- For each of the 338 tasks the result in the log is the same, the densities included. Only the CPU times differ: 15 537.672 s here, 15 724.055 s there.
- The printed parts of the sum are the same.
- The keys differ, as they must: the checker was changed in between.

The older run took 4 of its 338 results from the log of two earlier calls. This one took none, so the interval no longer rests on a log.

## What is still assumed

- What the checker prints under "What is assumed, not proven", and the proof of theorem (Z27).
- The software and the machine. Both runs were made by us, with the same versions of the libraries and nearly the same code. The same result twice is no independent check.
- That `output.txt` is what the program printed. The key does not prove that a run took place. To check that, run it again.
