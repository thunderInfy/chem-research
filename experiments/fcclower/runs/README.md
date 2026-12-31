# Run of the checker for the lower bound of fcc helium

The result, the parts of the gap and the limits are in sections 7 and 8 of [`notes/fcc-lower-strip.md`](../../../notes/fcc-lower-strip.md). The folder `helium-26` has

| file | what it is |
|---|---|
| `output.txt` | what the checker printed, unchanged; the last lines are the result |
| `provenance.txt` | start and end, the key of the log, sha256 of the certificate, of the program files and of the log |
| `rows.csv` | one line per orbit: k, size, l rounded down, Λ rounded up, the three slacks of (S), CPU time. Written from the log by [`rows.py`](rows.py), which also tests the log: the rows are those of the certificate, one key, every checksum right |

The certificate is [`../certificates/helium-26.json`](../certificates/helium-26.json). It claims no energy: the bound is what the checker computes.
The log is not in git, because it is larger than 20 MB. We keep it. It holds the exact fractions and the density of each orbit.

| | helium-26 |
|---|---|
| log | 23,267,221 bytes, 513 lines (2 kinetic tasks, 511 orbits), sha256 `d2b87f84efb430709f419e3c05de02f17f696479680ca63560c6725ce12cc671` |
| CPU time | 5134 s = 1.43 h, the sum over the log: 4903 s for the orbits (mean 9.60, largest 16.44) and 231 s for the kinetic tasks. The clock showed 2 h 59 min |
| peak memory | 2.47 GB, in the kinetic tasks, which the pilot ran. The run itself took them from the log and stayed below 0.40 GB |

`output.txt` leaves out only the report of `time` that followed it.

Versions: Python 3.12.15, numpy 2.5.5, python-flint 0.9.0, FLINT 3.6.0, scipy 1.18.1 (only to find trial vectors). One process with `OMP_NUM_THREADS=1`, nice 10, on a shared machine.
The commands, from the top of the repository:

    OMP_NUM_THREADS=1 nice -n 10 uv run experiments/fcclower/check.py run experiments/fcclower/certificates/helium-26.json LOG
    python3 experiments/fcclower/runs/rows.py experiments/fcclower/certificates/helium-26.json LOG experiments/fcclower/runs/helium-26

**To run it again.** The first command makes the log again. The trial vectors come from a search in floats, so on another machine the last digits of l and Λ, the size of the log and its hash can differ. The key does not: it is a hash of the model, the proof without its orbits and the program files.
A run that was stopped goes on from the log.
