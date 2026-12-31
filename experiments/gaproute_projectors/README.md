# Projector bounds for argon by the gap route

Two numbers that a certificate of fcc argon needs, with the proofs in [`notes/gap-route-projectors.md`](../../notes/gap-route-projectors.md):
the curvature C₂ of the nonlocal potential, and the error e when its projectors are replaced by their Taylor polynomials on a sphere of
waves. This is not a checker of a crystal: it evaluates theorems for one set of parameters.

| file | what |
|---|---|
| `bounds.py` | both bounds in ball arithmetic (python-flint, 192 bits), and the tables of the note |
| `record.json` | its output; upper bounds are decimals rounded up, lower bounds rounded down |
| `samples.py` | direct evaluation at sampled k, ξ and f in 80-bit floats; shares no formula of the proof, and encloses nothing |
| `samples-degree.json`, `samples-sphere.json` | its two outputs, with the ratios bound / largest sample |
| `reading.md`, `reading.md.clean.json` | the report of the first reader, unchanged, and how that session was run; it is about the versions before any correction |
| `reading2.md`, `reading2.md.clean.json` | the same for the second reader; it is about the versions of commit 0cdda7d |
| `../../tests/test_gaproute_projectors.py` | the bounds against samples, errors made on purpose, the records |

    uv run python experiments/gaproute_projectors/bounds.py --write             # 4 CPU s
    uv run python experiments/gaproute_projectors/samples.py degree --write     # 40 CPU s
    uv run python experiments/gaproute_projectors/samples.py sphere --write     # 45 CPU s
    uv run pytest -q tests/test_gaproute_projectors.py

`largest at a corner` and `largest at random k` are norms, so the largest value over all f on the waves used; `random k and f` is one f.
80-bit floats need a machine where `numpy.longdouble` has them (x86); elsewhere the samples at d = 12 are below the rounding.

**What is trusted:** the proofs of the note, `bounds.py`, and FLINT. The proofs of Theorems 1 and 2 were read by a model in a first
session, those of Theorem 2' and Lemma 3 in a second one (below). Lemma 4 and the block rule for rounding come from the second reading; our
text and program for them have been read by nobody but us. The parameters are those of
[`../rhfnonlocal/estimate.py`](../rhfnonlocal/estimate.py); a test compares them and the operator PhP\*.

## The first reading

On 31 December 2026, 16:52 to 17:02 UTC, a clean-room Codex session (gpt-6.3-astra, effort high, codex-cli 0.177.3) got the projector note, the
general note and `bounds.py`, as they are in commit 174b914, and nothing else from us. Of its 36 tool calls none named a path outside its folder.
Its report is `reading.md`, sha256
`7ea2edf5177be9958a3428a5ac9a33d82708a7e312e5667c937d109c6f031694`.

**Result.** Theorem 1, C₂ = 1.9124496, Theorem 2, Lemma 2 and the tables of e are sound. The reader proved the numbers again with its own
interval arithmetic in integers, and found no violation in 216 combinations of changed parameters. We agree with every finding:

| finding | what was done |
|---|---|
| the text does not fix the signs of the s columns; with the listed h this matters | stated in section 1. With one sign changed our program gives 2.4715426 in place of 1.9124496; a test has it |
| "a checker needs K_p = 26 to 28" is wrong: 27, 26, 26 belong to one tail formula, and d = 8 passes at 25 | the sentence is corrected. Theorem 2' in the note, `split` in `bounds.py`, and tests. Our bound at d = 8, K_p = 25 is below 9.98e-9 Ry (the reader: 9.972e-9). The recommendation d = 9, K_p = 28 stays, for its margin |
| a search that finds d = 8 does not prove that smaller degrees fail | Lemma 3 with the reader's finite compression, computed in balls and tested: degrees 0 to 7 are excluded for these polynomials, for every K_p |
| the wedges, the radius, the counts and the diameters of the mesh are used without a proof | written out in section 2, checked in exact fractions in a test |
| Lemma 1 has to be applied to the whole linear combination; the matrix of sums does not split into blocks, the integrals do | said in the proof of Theorem 2 |
| Poisson's formula needs a class of functions | Lemma 1 is stated for Schwartz functions |
| "every k by symmetry" hides two steps | rotated pieces on the images, G relabelled outside the zone: at the start of the note |
| the rounding term has to carry the weight h^(1/2) and go into δ | corrected in section 3 |
| "below 3", "120 to 150" and "two units more" read like bounds | called samples, or values of the record |
| maxima chosen by float keys | maxima of balls. The lengths tie exactly, so no number changed |
| number of waves counted with a float | exact integers. No count changed |
| upper bounds printed through floats | printed from the exact ceiling. No old entry of `record.json` changed except the CPU time; entries were added |
| more Gauss points with the higher degree | said in section 5: 26 for 24 in one coordinate, 8 % |
| some numbers of the text are not printed by the program | `bounds.py` prints and records them |

**What it did not cover.** It read `bounds.py` and did not run it: python-flint and NumPy were not installed there. It did not run `samples.py`
or repeat its random points. It did not check where the parameters come from, the convergence of a density, the times, the number of columns, or
anything about a gap of argon. It has not seen the corrected text or program.

## The second reading

On 31 December 2026, 19:00 to 19:10 UTC, another clean-room Codex session (gpt-6.3-astra, effort high, codex-cli 0.177.3, web search off) got
the projector note, `bounds.py` and `record.json`, as they are in commit 0cdda7d, and nothing else from us. Of its 36 tool calls none named a
path outside its folder. Its report is `reading2.md`, sha256
`93ed5e6d073bc26b1aadd00e2d8a3f744329215bb8d9704af4dfc2c1f6f28415`.

**Result.** Theorem 2', Lemma 3, the wedges, the program and the record are sound. The reader computed norms of its own before it read the
proofs, got 89 decimals of the record again with its own interval arithmetic in integers, and found no violation in 512 combinations of
changed parameters (1,024 norms). The theorems and the recommendation d = 9, K_p = 28 stay. We checked each finding and agree with it:

| finding | what was done |
|---|---|
| WRONG: the room of 2e-13 at d = 8, K_p = 25 does not follow from the scalar rule, which gives 8.23e-8 Ry there without any rounding | the paragraph is written again with two rules, their proofs, and the room of each: 2.22e-13 by the block rule at (8, 25), 6.57e-11 by the scalar rule at (9, 28). `split(.., rounding)`, `scalar` and `room` in `bounds.py`, entries in the record, tests |
| GAP: that a checker needs more than 56,233 waves rests on a sample in floats | Lemma 4 with the reader's proof, `omitted` in `bounds.py` in balls, a test against a sample |
| GAP: a search that finds 27, 26, 26 does not prove that they are the smallest | the proof that B decreases with K_p, and the values one step below; a test encloses these from both sides |
| Theorem 2' should state K_p > k_max + 1/r₁, as the square alone allows a K_p that is too small | stated so. `shell_tail` also asks for r₀²(K_p−k_max)² > 5, which the theorem does not need |
| "Taylor polynomials" of the potential are those of P | said at the start of the note |
| 1.9124 and 2.4715 are nearest decimals, not upper bounds | replaced by 1.9124496 and 2.4715426 |
| "120 to 150" stands next to a table with 152 | 123 to 152, the values of the table |
| 22.41 does not follow from the printed norms | said that the product uses the norms before rounding |
| mesh points are counted before any identification by reciprocal vectors | said in section 2 |

The reader also gives an example of a coefficient table stored in binary64, with η below 1.64e-15. We did not check it and do not use it.

**What it did not cover.** It could not run `bounds.py`: python-flint, NumPy and mpmath were not installed there, so it read the program and
trusts what FLINT documents. Its tests with changed parameters are floats and enclose nothing. It was told not to judge Lemma 1, Theorem 1,
Theorem 2 and Lemma 2 again. It did not check the general note, the first reading, `samples.py`, the origin of the parameters, the times,
the density, or anything about a gap of argon. It has not seen the present text or the functions that were added after it.
