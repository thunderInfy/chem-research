# fcc against hcp helium, derived and computed a second time without our answer

**Status: a second derivation of d > 0, up to rounding.** Here d = e(fcc) − e(hcp) per atom, for helium in reduced Hartree-Fock with a local GTH pseudopotential. A language model of another family got the statement of the model and nothing else, chose its own method, and found d in [9.2399, 9.2423] µRy, so hcp is lower. Its proofs are on paper. They have had two readings, one by us and one by a separate Claude session, which found one gap that can be repaired and no error that changes a number ([below](#a-reading-of-its-proofs)); no person outside the team has read them. Its numbers are ordinary floating point, and no rounding error is enclosed. Our own result is in [`fcc-hcp-helium.md`](../../notes/fcc-hcp-helium.md).

    uv run python experiments/fcchcp_blind/compare.py                                     # from its logs, about a second; exit code 1 on a mismatch
    uv run python experiments/fcchcp_blind/compare.py experiments/fcchcp_blind/rerun/log  # from our rerun of its programs

## The answers

E in Ry per cell (fcc 1 atom, hcp 2), electrons only; d in µRy per atom, with the ions.

| | E(fcc) | E(hcp) | d |
|---|---|---|---|
| ours, certified | [−1.4058228752, −1.4058099906] | [−2.8118998647, −2.8118545931] | [6.230373, 41.750602] |
| its bounds, proofs on paper and numbers in floats | [−1.4058217878, −1.4058217866] | [−2.8118584398, −2.8118584375] | [9.2399, 9.2423] |
| its estimate | −1.405821786799 | −2.811858437634 | 9.24100 ± 0.020 |
| our floats, estimate | | | 9.25 ± 0.05 |
| DFTK, floats, cutoff 700 Ry | −1.4058217645 | −2.8118583900 | 9.239 |

The DFTK values are from [section 3 of the note](../../notes/fcc-hcp-helium.md): meshes 8×8×8 for fcc and 8×8×5 for hcp, not matched, so the last digits of its d mean little. Its hcp value is twice the value per atom there, and its d uses our ion term, 98.191 µRy.

## Who and how

gpt-6.3-astra at high effort, in the Codex command line program 0.177.3, on 31 December 2026, 10:52 to 11:06 UTC, 71 tool calls. It worked in a closed folder with numpy, scipy and python-flint, and used the first two. Web search was off, and the log shows no use of the network.

- **It got** `prompt.md`: the two crystals, the pseudopotential, the functional, the convention for the ions, and the question.
- **It did not get** our answer, method, programs or notes, nor the sign of d.

The audit of its session flags two calls for a path outside the folder. Neither is a file. Call 35 writes `reading.md`, and the flagged text is the Markdown code fence `~~~python`; call 68 is a `sed` command, and the flagged text is its expressions.

## How the methods differ

Both sides start from convexity: the energy is bounded through the linear problem at one fixed density. After that:

| | ours | its |
|---|---|---|
| zone integral | grids, with the error bounded through a strip in complex k | trial orbitals polynomial in k, integrated exactly by Gauss quadrature on the wedge |
| lower bound | lower bounds of the levels at the grid points | a block Temple inequality: the residual of the trial orbitals, over the whole zone |
| upper bound | one explicit state from a trigonometric polynomial in k; for hcp another grid argument also gives one | the energy of its trial orbitals |
| no further band below | one μ with n levels below it, carried from the grid to all k by the strip | a separate test of H(k) for all k: level n+1 at or above β = 0.05 Ry |
| arithmetic | ball arithmetic and exact fractions in the checkers | floating point |

Its bounds, with n doubly occupied bands, τ = 3·10⁻¹¹ Ry and q, a, R, ε from its programs:

    E ≥ B0 − 0.70 q − 2R/[0.13 (1 − ε)] − 2nτ
    E ≤ B0 + 0.70 q + (a + 4000 q)²/2 + 2nτ

**Shared:** the model as stated. Both sides use the same functional, pseudopotential, lattice constants and convention for the ions. An error in the model, or in how we wrote it down, would show in neither.

**Not enclosed:** any floating-point quantity on its side. That covers the geometry and shell tests, the exponentials, the Ewald sums, the Fourier coefficients and transforms, the Cholesky factors and eigenvalues of the band test, the polynomial coefficients, the Gauss nodes and the integrals. Its text says so.

## Our rerun of its programs

We took the programs from the text of `reading.md`, not from its folder, and ran the text's shell block unchanged in an empty directory with OMP_NUM_THREADS=1. The eleven programs in the text and those left in its folder are identical.

Everything came out again: apart from the times, all 166 lines of its logs are identical in ours, to every printed digit. So the differences in the numbers below are zero, and so are those in the intervals.

| | fcc | hcp |
|---|---|---|
| B0, Ry | −1.40582178675342 | −2.81185843769993 |
| R, Ry² | 5.405958·10⁻¹¹ | 1.097415·10⁻¹⁰ |
| q | 5.5021474·10⁻¹⁶ | 6.1217165·10⁻¹⁷ |
| a², low part | 7.044305595·10⁻¹³ | 9.407181837·10⁻¹⁴ |
| a², allowance for the tail | 1.908940936·10⁻¹⁶ | 3.924766772·10⁻¹⁶ |

This shows that the programs do what its text reports, on the same machine and with numpy 2.5.5, scipy 1.18.1 and CPython 3.12.15. It is no test of the programs or of the rounding.

It took 24 min 54 s, and 7 min 32 s of CPU time (user) on one thread, at low priority on a busy machine, on 31 December 2026.

To run them, with `python3` from our locked environment first on the PATH:

    cp experiments/fcchcp_blind/*.py experiments/fcchcp_blind/run.sh DIR     # DIR: an empty directory with 1 GB free
    sh run.sh > log 2>&1                                                     # in DIR

## Plane waves of our own: sampled

`planewaves.py` is ours and uses neither route. At 5 random k in the wedge of each crystal (seed 301) it finds the lowest n+1 eigenvalues of H(k) at its density s, with plane waves |k+G| ≤ 41 and an iterative solver. From its side it takes s and the values to compare with. This is a sample in floats, not a proof for all k.

- Its Ritz values for the lowest n levels are above ours by 0.5 to 3.2·10⁻¹³ Ry, both in its whole trial space and for its polynomial orbitals. That is the size of our solver's own error, so no difference is seen. Going from |k+G| ≤ 34 to 41 lowers our occupied levels by at most 7·10⁻¹² Ry.
- Our level n+1 is 0.795 Ry or higher in fcc and 0.688 Ry or higher in hcp at these points, far above β = 0.05. Ten points say nothing about the k between them. (The 0.117 and 0.120 in its own test for all k are eigenvalues of a comparison matrix that must be positive; they are not levels.)

    uv run python experiments/fcchcp_blind/planewaves.py DIR --out FILE    # DIR: where run.sh ran; about 2 minutes on a busy machine

## A reading of its proofs

A separate Claude session (claude-opus-5-6, medium effort) read the whole text, with the programs that `reading.md` here leaves out, on 31 December 2026, 11:08 to 11:41 UTC, in a closed folder with that text and `prompt.md`, without this repository and without the web. It was asked to find the error. Its report is [`attack.md`](attack.md), unchanged; the labels in it are the reader's. We have read the proofs too, but keep no separate report of that.

**Nine of the ten steps are sound; one has a gap, which can be repaired, and no number changes.** The trace inequality (step 3) says that X must be invertible and gives no reason. Here A = β − H, D = Y\*AY > 0, Λ holds the positive eigenvalues of A, and X the components of Y along their eigenvectors. The repair:

> D ≤ X\*ΛX with D > 0, so Xc = 0 gives c\*Dc ≤ 0 and hence c = 0; X is square, so it is invertible.
> X is square because A has EXACTLY n positive eigenvalues: at most n by the gap test (level n+1 at or above β at every k), at least n because D > 0.

With n+1 positive eigenvalues the inequality can fail; the report has an example.

**Recomputed by the reader, with its own code in floats:**

- the gap test, with its own coarser density (harmonics up to 23, not the density s of the text): minima 0.117025 (fcc) and 0.120364 (hcp), against losses between the mesh points of at most 0.0180 and 0.0134;
- both Ewald sums, to the 16 digits of the text;
- the sums behind τ, 1.7949·10⁻¹¹ and 2.3536·10⁻¹¹ Ry;
- energies on finite meshes, up to 8×8×8 for fcc and 8×8×5 for hcp. They support the text's values on those meshes to about 4·10⁻⁹ and 7·10⁻⁹ Ry per cell, and say nothing about widths of 10⁻⁹;
- the final arithmetic, from the numbers in the text.

**Only read by it, not recomputed:** B0, R, q, ε, the window [−0.34, −0.082] Ry of the Ritz matrix M, and a² for the final trial state. It ran none of the programs. What we have on these:

| | what covers it | what that is worth |
|---|---|---|
| all six | our rerun prints the same values | the same programs again, so no independent check |
| B0, R, q, a² | `compare.py` finds the logged values equal to those in the text, and R, q, a within the allowances | agreement of records; nothing is recomputed |
| ε, upper end of M | `compare.py` asks ε ≤ 10⁻⁶ and the upper end ≤ −0.08 in the logs | the same; it does not read the lower end of M |
| M | `planewaves.py`, our own solver, agrees with its Ritz values at 5 random k per crystal | independent, but a sample in floats |

So B0, R, q, ε and a² have not been recomputed by a program that is not its own.

**The sign alone needs far less than the interval.** By the reader's estimate, which we have not redone, errors of 10⁻⁶ Ry per cell in B0 and any proved R(fcc) ≤ 10⁻⁷ Ry², about 1800 times its value, would be enough together with the other tolerances in its table ("What needs interval arithmetic" in [`attack.md`](attack.md)).

The report also lists eleven differences or omissions between the programs and the text, none of which changes a number. For example, `checkgap.py` does not subtract the loss between the mesh points, and no program asserts the constants that the proofs use.

## Files

- `attack.md`: the report of the reader, byte for byte, sha256 `4c3fbac379a13d07cda2873fcb38ffe6433c33ca6ef31b936b4aac91b1f3a8d3`.
- `reading.md`: its text. The code of its twelve blocks is left out, because those are the programs and `run.sh` here; the headings are still there. (The whole text has 875 lines, sha256 `d4968bd8e03ad6428b39e46615fc26d2d40dc6277d1791a7801b023386f20d76`.)
- `prompt.md`: what it was given.
- `he.py`, `est.py`, `separate.py`, `checks.py`, `gap.py`, `train.py`, `checkgap.py`, `compress.py`, `integ.py`, `density.py`, `audit.py`, `run.sh`: its programs, unchanged. Do not repair or tidy them; a test compares their hashes.
- `logs/`: what they printed in its session.
- `rerun/log`: what they printed when we ran them. The lines of our wrapper (path of Python, dates, total times) are left out.
- `compare.py`, `planewaves.py`, `planewaves.json`: ours.

Its arrays (.npz, hundreds of MB) are not here; `run.sh` makes them again.

## What `compare.py` asks

1. The logs have the B0, R, q, a² and ion energies that its text states, to the digits stated.
2. The two formulas above, evaluated in fractions from the logged numbers, give the intervals of its text.
3. Those intervals, and that of d, lie inside ours. Ours are read from our records through `experiments/fcchcp/decide.py`.

[`tests/test_fcchcp_blind.py`](../../tests/test_fcchcp_blind.py) runs this on both logs and checks that an altered number is noticed; it also compares the hash of `attack.md`. It checks arithmetic and agreement, not its proofs.
