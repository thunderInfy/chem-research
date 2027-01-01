# The argon model, derived and computed a second time without our answer

**Status: an estimate in floats that agrees with our proved interval. It proves nothing and narrows nothing.** A language model of another family got the definition of our argon model and nothing else, chose its own method, and found E = −6.146605295 ± 2·10⁻⁹ Ry per cell. Our interval is [−6.14660530423489, −6.14660529430144] Ry ([Theorem 11](../../notes/theorems.md#11-fcc-argon-by-the-gap-route)). The ± is an empirical allowance from its convergence experiments, not a bound.

The model is fcc argon at a = 10.04 bohr with the GTH-PADE-q8 pseudopotential in reduced Hartree-Fock: no exchange, no correlation. E is the electronic energy, without the Ewald energy and without the G = 0 constant. None of this says anything about real argon.

    uv run python experiments/argon_blind/compare.py                                  # from its text, a second; exit code 1 on a miss
    uv run python experiments/argon_blind/compare.py experiments/argon_blind/rerun/log # also compares our rerun with its text

## The answers

Ry per cell for E, Ry for the levels.

| | blind | ours, proved |
|---|---|---|
| E | −6.146605295 ± 2·10⁻⁹, estimate | [−6.14660530423489, −6.14660529430144] |
| E on its grid of 16³ points, one-sided bounds | [−6.146605305, −6.1466052948], paper arguments and floats | |
| E over all k, one-sided bounds | [−6.223956, −6.139939], paper arguments and floats | |
| largest fourth level | 0.51038420 ± 5·10⁻⁸ at Γ, from a search | at most 0.5119162 |
| smallest fifth level | 0.77430477 ± 5·10⁻⁸ at Γ, from a search | at least 0.642345 |

- **The rule** was fixed on 1 January 2027, 08:07 UTC, before the result was seen: it agrees if its E with its own uncertainty overlaps our fine interval, and above 10⁻⁶ Ry of uncertainty the comparison would be weak. It agrees. Its value itself lies 9.2·10⁻⁹ Ry above our lower end and 7·10⁻¹⁰ Ry below our upper end.
- **The levels are no exact test.** Its levels belong to the self-consistent operator, ours to the operator of a trial density. We expected its fifth level to be at least about 0.642345 Ry, and it is. A search can miss a better k, as its text says.
- **Its one-sided bounds are not certificates:** nothing encloses the rounding.

**What this tests:** our reading of the model (the pseudopotential in real space, the factors of two, the conventions) and the value. An error there that moves E by much more than 10⁻⁸ Ry would have shown, unless it made the same one. **What it does not test:** our proof, our programs and their error bounds, and the definition itself, which both sides share. The proof stays ours, with its own assumptions.

## Who and how

gpt-6.3-astra at high effort, in the Codex command line program 0.177.3, on 1 January 2027, 08:06 to 08:23 UTC, 120 tool calls (`reading.md.clean.json`). It worked in a closed folder with numpy, scipy and python-flint, and used the first two. Web search was off, and the audit counts no call that uses the network.

- **It got** `prompt.md`, with a few lines around it on working alone, the packages in the folder and where to write the report.
- **It did not get** our interval, method, programs or notes.

**The audit flags calls 111 and 120** for a path outside the folder. We read both in full in the log of the session. Each writes a shell script or text, enters `verify_appendix/`, a folder it had made in its own, and extracts the programs there from its report. The flagged texts are the awk pattern `/^### File / …` and paths such as `../reading.md` and `../reproduce.sh`. From `verify_appendix/` those are files in its own folder; the audit resolved them from one level higher. Neither call left the folder.

## Its method, in short

Plane waves in a common sphere up to 380 Ry (31,415 waves), a block Davidson solver, a reduced space of 160 functions, primitive grids centred at Γ up to 16³ points, and a self-consistent density. Its allowance is a sum: cutoff 4·10⁻¹⁰, k grid 7·10⁻¹⁰, self-consistency 5·10⁻¹¹, reduced space and floats 5·10⁻¹⁰ Ry, rounded up to 2·10⁻⁹. Our lower end comes from a bound on the curvature in k and a gap proved over the whole zone ([the runs](../gaproute_bands/README.md)).

## Our rerun

All 21 steps of its `reproduce.sh`, in order, on the programs extracted from `reading.md`, one thread, on 1 January 2027: all ended without an error, in about 6.5 minutes of running time. We ran steps 1 to 14 first and 15 to 21 an hour later, so the log has two parts. The steps cover the self-consistent runs, grids 4 to 16 (so also grid 10), the cutoff table, its checks (a) to (d), the levels at Γ and their search over the zone, the count of levels, and the one-sided bounds.

- **All 53 energies and levels that `compare.py` looks up come out as in its text**, to 5·10⁻¹⁴ Ry beyond the rounding of the text. Where the text gives all digits, as in (d), ours are identical.
- **Its two one-sided intervals** come out as [−6.146605304262, −6.146605294870] and [−6.223955331495, −6.139939362543] Ry; the text rounds both outward. The paper arguments behind them are not checked by this.
- **One slip in the text.** Under (a) it says that the projectors differ from the quadrature by at most 2.78·10⁻¹⁷. Its own log and our rerun both print 5.55·10⁻¹⁷ for one of them. This changes nothing.

**Not compared by program:** the other numbers in its text, such as the residuals and the changes of the levels near Γ. What the 21 steps print of them is in the log.

We used Python 3.12.15 with numpy 2.5.5 and scipy 1.18.1, the same versions of numpy and scipy as in the closed folder, and the same machine. A rerun shows that the programs do what the text reports. It is no test of the programs.

    mkdir DIR && cp experiments/argon_blind/programs/* DIR                 # DIR: a new folder outside the repository
    uv run python experiments/argon_blind/rerun/rerun.py DIR               # all 21 steps; "1 14" at the end: only those

## Files

- `reading.md`: its report, byte for byte, sha256 `b957b2d502f299682af74133b46023512b11ae884ad8d3f4fad7977aaea7a6cc`.
- `prompt.md`: the question. Its sha256 is the `brief_sha256` of the manifest.
- `programs/`: the fifteen files of its appendix, extracted with the awk line of the report and unchanged. Do not repair or tidy them; a test compares them with the report.
- `reading.md.clean.json`, `audit.txt`: the manifest and the audit, in a public form (below).
- `public_manifest.py`: ours, makes that public form from the raw files.
- `rerun/rerun.py`, `rerun/log`: our driver and what it printed.
- `compare.py`: ours. It takes our numbers from `experiments/gaproute_bands/results/` and its numbers from `reading.md`. [`tests/test_argon_blind.py`](../../tests/test_argon_blind.py) shows that a shift of 10⁻⁷ Ry either way is reported as a miss.

**Left out of the manifest and the audit:** local paths and the name of the desk that asked the question, because they describe our machine and not the run; and the text of the prompt, which is `prompt.md`. The 1575 files of the three packages are one entry, with their versions and one sha256 over the sorted lines `<sha256>  <path>`. The raw files are kept by us: `manifest.json` has sha256 `fc1017c4f4b3c08bc6bc6911e89d7c8373dc6c4b93989dd9d65c30bb2e090ef2`, `audit.txt` `8e17551be5eb578c718e24561f5f7835a4abc4783410a7b3a1eda276addb15d9`. In the audit only the path of the log was shortened.
