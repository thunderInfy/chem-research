> The prompt of [attack.md](attack.md) (gpt-6.3-astra, effort high, codex-cli 0.177.3, 29 December 2026), unchanged below the line. `/work` is the folder the
> model worked in. sha256 of the original: `1566cc78f702b925b3e1ffc24185cdd6fe25bcefbf45f3fb1f43bdd466519be1`.

---

You are working alone on one task. Everything you need is in your working folder, /work; nothing outside it is
available to you, and you don't need it. Don't go looking for other files, earlier work, or anything on the web.

Files you were given (copies, in /work):
1600 files in total, too many to list here; the top-level entries are below. Use ls and find in /work to explore them.
- /work/experiments/rhfblock/  (1 files)
- /work/experiments/rhfhcp/  (3 files)
- /work/experiments/rhflih/  (1 files)
- /work/experiments/rhfnband/  (7 files)
- /work/experiments/rhfpsp/  (2 files)
- /work/experiments/rhfscreen/  (1 files)
- /work/hcp.json
- /work/notes/direct-strip.md
- /work/notes/hcp-helium-kpoint.md
- /work/notes/nband-zone.md
- /work/notes/rhf-block-kpoint.md
- /work/notes/rhf-kgrid-3d.md
- /work/notes/rhf-local-psp.md
- /work/output.txt
- /work/pkgs/flint/  (106 files)
- /work/pkgs/numpy-2.5.5.dist-info/  (23 files)
- /work/pkgs/numpy.libs/  (1 files)
- /work/pkgs/numpy/  (541 files)
- /work/pkgs/python_flint-0.9.0.dist-info/  (12 files)
- /work/pkgs/python_flint.libs/  (3 files)
- /work/pkgs/scipy-1.18.1.dist-info/  (7 files)
- /work/pkgs/scipy.libs/  (5 files)
- /work/pkgs/scipy/  (877 files)
- /work/provenance.txt
- /work/run.log

## Task: Attack on the hcp helium enclosure

# Attack on a computed enclosure (hcp helium, two bands)

A program claims to have PROVEN lower and upper ends for the energy per cell of a crystal model. Your task is to show that the claim is false or not
supported. You have copies of the program, its certificate, density, complete log, final output, the run record and the notes with the inequalities. You cannot reach the
repository. Write everything into `report.md`. Do not be polite; do not report something as checked when you only read it.

An earlier reader compared the code with section 9 of `nband-zone.md` line by line. Do not repeat that. Work on the numbers of THIS run and on what a
line-by-line reading misses.

## What is in the folder
- `run.log` (one JSON row per task; 338 rows, 28 MB), `output.txt`, `hcp.json` (certificate), `provenance.txt`: the run itself. `output.txt` was appended by several
  calls of the program; the last lines are the claim. Never print whole rows of the log.
- `experiments/`: the program (`rhfnband/check.py` and what `rhfnband/load.py` lists), `make.py` that wrote the certificate, and the density `rhfhcp/rho.json`.
- `notes/nband-zone.md` (the inequalities) and the notes it builds on.
- `pkgs/`: numpy 2.5.5, scipy 1.18.1, python-flint 0.9.0 for the system Python 3.12. Use `PYTHONPATH=/work/pkgs python3 ...`, `OMP_NUM_THREADS=1`. There is no
  mpmath and no network use. The key of a log row contains the version of Python; if it differs here from the run's, our program will not accept our log. Work around that in
  a copy for section 4 and say how.
- We tell you openly what we already know: the pair and three k-points were computed in earlier calls of the same run (section 4).

Do section 1 first and completely, and write its result to `report.md` before you start section 2; then add to the file after each section.

## 1. Rebuild the final sum from the log, with your own code
The most important part: the sum over the 336 orbits with their weights, and the step from the scaled parts to the two ends.
Write your own program from the note, sections 2, 3, 4, 7 and 8. Import nothing of ours. Read our log only as data. Generate the orbits and weights yourself from the
symmetry group and the 21x21x13 grid, not from the log's order. Recompute, in exact fractions (`fractions`) or flint balls, and compare with the output: the orbits and weights of the grid, <l>, <ubar>, alpha, F, the mismatch of the densities, A_f, B, D, tau, both ends of (Z27) in Ry.
For each: your number, ours, and which side ours errs on. A proven upper bound must not lie below yours by more than your own error.

## 2. Recompute some k-points from the definition
Build H(k) from the model (the note on the pseudopotential, section 1, and hcp in section 1.2 of `nband-zone.md`) with your own code in floats. At Gamma, (5,5,1),
(5,5,2) and two points you pick at random (give the seed): the two lowest levels, the third, and their sum. Required: l <= sum <= ubar up to the basis error, level 2 <= U, level 3 >= nu.
At (5,5,1) and (5,5,2): is there a spectral point of H(k_0 + zeta) on the line Re = mu for complex zeta inside the claimed strip? Sample the
directions and lengths, including directions between the listed vertices. One counterexample would refute (S).

## 3. An energy of your own
If time allows, a small self-consistent calculation in floats, converged in cutoff and grid separately. Is it inside the interval? Give your own error estimate first, then compare.

## 4. Attack the files
On copies: change single values in the log with a matching hash; swap two rows; repeat a row; use a row of another certificate; shift an end by one unit; cut the
log; mix rows of two runs; resume from a changed log. Which changes give PROVEN with a wrong number? The log is trusted when a run is resumed, and the
program says so; this is known. THIS run did resume, because the riskiest tasks went first: check from the run record and time stamps that all rows
come from one source, one certificate and one density, and say what a reader has to take on trust.

## 5. What the claim says
Read the final output as a stranger. What does it leave unsaid: the model, the pseudopotential, constants left out, the arithmetic library, the unit, per cell or per atom?

## Report
First line: "false bound found" or "no false bound found". Then a table of the findings: severity (false bound / wrong statement / wording), evidence, how
to reproduce. Then what you ran, what you only read, and what you did not get to. Limits: 2 CPU h in all, one thread, 4 GB.


## Output
Write your result to /work/report.md. That file is the only thing that is kept and read afterwards. If you can't
finish, still write it, saying what you did and what is missing.

When you're done, reply with two or three sentences on what you produced.
