# The gap check for a diamond model, with verified arithmetic

Status: **proved by a run** of `diamond_gap.py` under the [assumptions](#assumptions) below: λ₅(H(k)) ≥ 2.2037 Ry for every k, so at most four levels
lie below 2.2037 Ry at every k. The operator is that of ONE fixed trial density in reduced Hartree-Fock (no exchange, no correlation) with
GTH-PADE carbon (q4) and a = 3.566810 Å. A model of another family has read the program and the note in a clean room and
confirmed the bound ([the reading](#the-reading-and-what-was-done)). No person outside the team has read them.

This is the gap half of the gap route. It bounds no energy. It does not show that λ₄ < 2.2037 Ry (floats say so, see [below](#what-it-does-not-say)), nor that the density is
self-consistent. It says nothing about real diamond.

| file | what |
|---|---|
| `diamond_gap.py` | the check: Lemma 7 on every cell, the verdict, the record |
| `diamond_model.py` | crystal, pseudopotential, signs, trial file, potential and its tail, two projector columns |
| `make_diamond.py` | makes the trial file from a float density; not trusted |
| `float_levels.py` | levels in plain floats from the formulas, for comparison; proves nothing |
| `trial.xz`, `record.json` | the trial file (4416 bytes) and the record of the run |
| `reading.md`, `reading.md.clean.json` | the report of a clean-room reader, unchanged, and how that session was run; it is about the texts and tests of commit a21052d, before any correction |
| [`../../notes/gap-route-diamond-symmetry.md`](../../notes/gap-route-diamond-symmetry.md) | Lemmas D1 to D3: the signs, the stars that vanish, the Gram matrix, the tail |
| `../../tests/test_diamond_gap.py` | tests and planted errors, about 30 s |

Unchanged from the argon check [`../gaproute_bands`](../gaproute_bands/GAP.md) and imported from there: the cells, the float matrices with radii, Lemma 7 for a finite
block, the exact squares, and the choice of the waves in I and J. The bounds of the projectors come from [`../diamond_projectors`](../diamond_projectors/README.md).

    uv run python experiments/diamond_gap/diamond_gap.py experiments/diamond_gap/trial.xz --record OUT.json      # the run below, about 50 s
    uv run python experiments/diamond_gap/diamond_gap.py experiments/diamond_gap/trial.xz --cells 136            # the cell with the smallest margin
    uv run python experiments/diamond_gap/float_levels.py experiments/diamond_gap/trial.xz 60                    # floats
    uv run pytest -q tests/test_diamond_gap.py

The last line of a completed run is `PROVED`, `UNKNOWN` with the reason, or `PART` if only some cells were asked for and these passed.

## Result

| mesh | β' | cells, points | (1 + C₂/2)L | smallest margin ≥ | smallest margins, by cell | CPU | peak memory | verdict |
|---|---|---|---|---|---|---|---|---|
| m = 4 | 2.2037 Ry | 192, 75 | 0.047944 Ry | 0.01281 Ry | 136: 0.01281, 157: 0.02163, 156: 0.02248, 155: 0.02353 | 44 s | 0.12 GiB | PROVED |

Settings: block below 60 Ry (607 to 631 waves), J below 15 Ry (67 to 88 waves), η = 0.03, C₂ = 1.7665430 (the program proves 1.76654291 again),
b ≈ 33.8024 Ry, τ ≈ 3.996e-9 Ry. These two and the loss 0.047944 Ry in the table are rounded for reading and are not outward bounds; the program uses balls or exact fractions. Trial density `db8b983ebc3ef0e4cfbd29f6b330949a45712f22884347b6c7a65eac1bb2c8c1`. The hashes of the eleven program files are in the record.

Cell 136, with the smallest proved margin of this run, has the corners (1/2, 0, 0), (3/4, 0, 0), (3/4, 1/16, 1/16), (3/4, 1/8, 0), in units of 2π/a, next to the point 0.813 of Γ–X where the float study has
the lowest fifth level. The margin is a proved lower bound of the lowest eigenvalue of the matrix W of Lemma 7 after the loss of the mesh has been taken off.
It is not the distance of λ₅ from β', and the cell with the smallest margin need not hold the lowest fifth level. The float study expected +0.0125 Ry.

**Changes of settings:** none in the numbers. T is taken from the weakest vertex or from the mean of the four vertices, whichever looks better in
floats; the centre of the cell, the third choice of the float study, was left out, because it needs one more matrix for each cell and the run passes without it.
The test that follows uses one T for all four vertices of a cell and trusts nothing about it.

## The trial file

An xz archive written by `save` in `../gaproute/check.py`, with the ten fields of an argon trial file and one more, `stars`. The energy half is meant to read the same file.

| field | type | content |
|---|---|---|
| `crystal` | text | `diamond` |
| `nq` | int64 | the density has the vectors 0 < \|m\|² ≤ nq; here 662 (\|G\| ≤ 24 bohr⁻¹) |
| `stars` | int64, n × 3 | the representatives m₁ ≥ m₂ ≥ m₃ ≥ 0, equal parity, by \|m\|² and then lexicographically; here 509 |
| `s` | bytes, 8 × n | for each representative the integer s·2⁵⁶, in byte planes (below) |
| `nk`, `columns`, `shift`, `u`, `c0`, `c1`, `c2` | as for argon | the energy half; empty here (`nk` = `columns` = 0) |

**Byte planes.** An integer x of 64 bits becomes z = (x << 1) XOR (x >> 63), the second shift with the sign, and z is written as 8 bytes, lowest first. Row j of the array holds byte j of every z, so row 0 has the
lowest bytes. To decode, put z together as an unsigned integer; then x = (z >> 1) XOR −(z AND 1). `u` is packed in the same way.

**Sign rule.** The origin is the middle of a bond, the atoms are at ±(1,1,1)a/8. The other members of a star have

> s_m = ε(m) s_rep,   ε(m) = (−1)^{(Σ_{i∈E}|m_i|)/2},   E = {i: m_i < 0} if that set has an even number of elements, otherwise its complement.

This gives every m of a star the value that the 48 operations ask for (Lemma D1 of the note), and the same sign serves the density, v, v² and the cosine column of the projectors. The sine column takes
another factor −1 for the operations that exchange the two atoms, which cancels in V_nl. The symmetry allows only 0 on
the stars with m₁+m₂+m₃ ≡ 2 mod 4 and a component 0, such as 200 and 420 (Lemma D2). It allows 222: here s = 0.1685 electrons there.

**Meaning of s.** As for argon, s_G is the Fourier coefficient of the electron **density itself**, in electrons per primitive cell, both spins counted, and the value 8 at G = 0 is not
in the file. It is not the coefficient of a square root, so the format does not make the density nonnegative. The gap statement does not need that: it holds for the potential of whatever
the integers are.
The energy half gets its nonnegative density from the columns.

**The reader refuses** another crystal, missing or extra fields, a row of `stars` that is not the representative that belongs there (also another order), a value other than 0 on a star that the symmetry kills,
wrong lengths and types, sizes out of range, integers of 2⁶² or more in `s`, and floats that are not finite. The tests have examples of each kind, not every possible violation.
**`u` is tested for type and shape only.** It is never decoded here, so integers of 2⁶² or more in it pass unnoticed. The gap statement does not use `u`; a program for the energy has to test it itself.
The digest is the sha256 of nq, the representatives and the integers of `s`, as little-endian int64.

**Where this one comes from.** [`../diamond_float/diamond.py`](../diamond_float/README.md), runs `24 24 6`, `24 24 8 c-24-24-6` and `24 24 g5 c-24-24-8` (375 k-points, the
density term left is 4.5e-17 Ry). The state `c-24-24-g5.npz` has sha256 `560f676fc066d677672d16b3f02d2253e468f98101c473fdb7cb60589b467e0f`; it is not in the repository. `make_diamond.py` averages over
each star: the largest difference inside a star is 6.7e-16 after the sign rule, and the largest value on the 35 stars set to 0 is 3.5e-20 (floats). A trial from
the run with 8³ k-points gave the same three worst cells, with margins that differ by one unit in the fifth decimal.

## What is claimed, and how

For every k and for every w of the class (W) of [the argon text](../gaproute_bands/GAP.md#which-density-and-which-h), read with the two-atom local part below,
λ₅(|G+k|² + w + V_nl(k)) ≥ β'. The class contains the exact potential of the trial density and the same potential rounded to 2⁻⁵⁶ and cut at nq; w₀ = 0 fixes the zero of energy.

1. Each cell is a simplex of the mesh m = 4; the program checks that they cover the region. All k follow by the symmetry of the crystal (Lemma D1).
2. Lemma 7 of [the general note](../../notes/gap-route-general.md#3-nonlocal-potential) with α = β' + τ + (1 + C₂/2)L and L = 3/8 of the largest squared edge. **One T for all four vertices**, here with four columns in every cell; the
   argument and the vertex routine allow fewer. Bounds at the
   vertices one by one would not do.
3. At each vertex: X_Q − b − α − r > 0 for the waves outside the block, and W > 0 by a Cholesky test with all radii.

| bound that differs from argon | status | where |
|---|---|---|
| local part (2/Ω)e^{−q²r²/2}[−4πZ/q² + (2π)^{3/2}r³(C1 + C2(3 − q²r²))] · 2cos(πσ/4), σ = m₁+m₂+m₃ | definition; the short-range part is tested by quadrature, the Coulomb part against its known transform | `local`, `potential` |
| its tail Σ_{\|m\|²>nq}\|V_m\|, with C2 | paper argument, Lemma D3; evaluated in balls | `local_tail` |
| signs in the stars and in v² | paper argument, Lemmas D1 and D2; the identities are tested in exact integers for 48 operations and \|m\|² ≤ 300, additivity for summands with \|m\|² ≤ 40. In each run `check_signs` tests the sign from the representative to every member on the sphere of v, and `tables` tests that v² is 0 on the killed stars. The signs of the other coefficients of v² are not tested again in a run; a test compares seven of them with direct sums, in floats | `sign`, `check_signs`, `tables` |
| ‖(V₊)_QQ‖ for two columns: the 2 × 2 Gram matrix of all rows minus that of the block | paper argument, note section 4, with Lemma 1' of the projector note | `gram_of_all_rows`, `outer_norm` |
| V₋ = 0, as the one number h is positive | trivial | `Diamond.__init__` |
| C₂ ≥ the curvature of V_nl | proved, Theorem 1 of the projector note; computed again in each run | `bounds.curvature` |

**Tested against floats** (`float_levels.py`, complex exponentials at the two atoms, no cosine and sine columns; it spreads s over a star with phases found from translations and does not call the sign rule above): six levels at four k agree to 1e-8 Ry on the same waves, below 25 Ry, for this density and for a model density with
a large value at 222. Levels at one k and at seven of its images agree to 1e-9 Ry. The formula of the projector in `float_levels.py` is tested by quadrature, `rows` of the checker directly at q = 0 only and otherwise through these levels.
The table below, with waves below 60 Ry, is from `float_levels.py` alone. No test compares it with the checker. In Ry, floats:

| k | λ₁ | λ₂ | λ₃ | λ₄ | λ₅ | λ₆ |
|---|---|---|---|---|---|---|
| Γ | 0.45977 | 2.12851 | 2.12851 | 2.12851 | 2.47784 | 2.47784 |
| 0.8125 of Γ–X | 0.91526 | 1.38439 | 1.64111 | 1.64111 | 2.29494 | 2.39797 |
| X | 1.13676 | 1.13676 | 1.61648 | 1.61648 | 2.31764 | 2.31764 |
| L | 0.93228 | 1.03538 | 1.90718 | 1.90718 | 2.66295 | 2.66295 |
| W | 1.22031 | 1.22031 | 1.41652 | 1.41652 | 2.77290 | 2.77290 |
| K | 1.14554 | 1.21601 | 1.33404 | 1.69285 | 2.39098 | 2.80880 |

## Errors made on purpose

| error | who reports it | what happens |
|---|---|---|
| wrong χ for one operation | the program | `UNKNOWN: the signs inside a star are not those of the two atoms` |
| the column of one atom with sin and cos exchanged, which makes it a copy of the other atom's (real columns (C ± S)/√2) | the program | the cell fails |
| β' raised to 2.30 and 2.35 Ry, above the lowest fifth level in floats (about 2.290 Ry) | the program | W > 0 fails in cell 136 |
| trial value at 111 changed by 2⁵⁵ units (half an electron) | the program | the cell fails |
| trial value at 111 changed by one unit | the digest | another digest; the cell passes, and the statement is true for that density |
| a value on 200 | the reader | refused |
| C2 left out | **a test only** | levels differ from the float program by more than 0.1 Ry |
| the local part halved, which is the even part of that of one atom | **a test only** | the same |
| half of the loss | **a test only** | the test compares L with the edge formula and with Σt_i\|k_i − k\|² at the centroid of each cell, where half of L is too small; the margin of cell 136 grows by more than 0.015 Ry against an honest run made in the same test |
| the longest row of 1 − R_PᵀR_P in place of its largest eigenvalue, in the norm of the rows left out | **a test only** | the bound falls below a finite sum over rows left out at the four corners of cell 32; at (11/16, 9/16, 1/4) 0.19721 against 0.20013 Ry |
| τ left out of α, everywhere or only in c, in the diagonal on J or in that on I | **a test only** | the test takes α back out of the three places and compares it with β' + τ + (1 + C₂/2)L |

For the five marked rows the verdict of the program is no protection: it would be about another operator, or a wrong proof could pass. They rest on the tests and on reading. For the two wrong local parts we have not run the
check at β' = 2.2037 Ry and do not say what it would answer. In general a verdict is about the operator that the program has; it cannot tell that another one was meant.

The test of the longest row was added after the reading. In floats that error gives too small a norm at 627 of the 768 corners, by up to 0.0029 Ry. The older test took a k where it cannot be seen.

## What it does not say

- No energy, and nothing about diamond with exchange or correlation, or about the real crystal.
- Not that λ₄ < β'. At the six points of the table above the largest λ₄ is about 2.12851 Ry, at Γ, in floats; an upper bound of λ₄ is the business of the energy half.
- Not that the trial density is self-consistent or nonnegative.
- If a β' fails, that is no upper limit for λ₅.

If a later trial or β' leaves no margin, a finer mesh is the first repair: the loss falls as 1/m², to about 0.0307 Ry at m = 5 (126 points). The second is L = 1/4 of the longest
squared edge in place of 3/8, [proved](../../notes/gap-route-mesh-loss.md) for these cells. It would give back a third of the loss, 0.0160 Ry, on the same mesh. The run passes
without it, and the program uses 3/8.

## The reading, and what was done

The [reading](reading.md) was made on 1 January 2027 by a model of another family (gpt-6.3-astra, high effort) in a clean room ([how](reading.md.clean.json)). It worked in two passes. In the first it
had opened only the general note, `core.py` and `trial.xz`; then it opened the programs, the record, the tests and the notes. numpy, scipy and python-flint were missing there, so it ran neither our program nor our tests.
It confirmed λ₅(H(k)) ≥ 2.2037 Ry for every k for the density of the digest above, and found no fault in the program. We checked each finding ourselves. All of them are right.
The result, the programs, the trial file and the record are unchanged; what changed is one test file and text.

| finding | verdict there | answer |
|---|---|---|
| the program, the lemmas and the bound | SOUND | unchanged |
| tests: a wrong norm of the rows left out is not seen | GAP | **Repaired:** the row norm in cell 32 was computed again, with the reader's numbers, and has a test |
| tests: τ could be missing from α | GAP | **Repaired:** a test for the three places. It wraps functions of the program and edits none |
| symmetry note: v real because of (S); ε depends on a choice; "exactly one v"; "is the largest eigenvalue" | WRONG as worded | **Repaired** in the [note](../../notes/gap-route-diamond-symmetry.md), sections 1, 3 and 4. Lemmas D1 to D3 stand |
| file format: where `save` is, the byte planes, 2⁶² in `u`, "each has a test" | WRONG as worded | **Repaired** in the text: The trial file. No code changed |
| signs and tests: what is tested, where and how far | WRONG as worded | **Repaired** in the text: the table of bounds, Tested against floats |
| planted errors: what the tests do, what a verdict can show | WRONG as worded | **Repaired** in the text: Errors made on purpose |
| numbers: "at most 2.1285", rounded values, the worst cell, four columns | WRONG as worded | **Repaired** in the text: Result, What is claimed, What it does not say |
| the last line of a run | to qualify | **Repaired** in the text: of a completed run |
| origin of the density, the run with 8³ k-points, times, memory, expected margins cannot be verified from the files | not verifiable | **Not repaired:** they are our reports, and the proof does not use them |
| projector note, section 2: the common test "has to beat" the loss | the bounds are SOUND; sufficient only | **Repaired** in the [note](../../notes/gap-route-projectors-diamond.md): it is enough |
| a program for the energy needs its own checks | open | said above, for `u` |
| docstring: "no program reads" the record | too strong | the file is hashed in the record; see the list below |

**The program of the reader** is at the end of the reading. It was written by that model from the definition of H, after the blind first pass. It uses no code of ours and no number of the record. It shares with us the trial file, the splitting
into blocks with one T for each cell, and the paper behind them: Lemmas 6' and 7, the loss with 3/8 and the tail of Lemma D3. Its own are the decoding of the file, the convolution in integers, the proof of the curvature, the test of positivity and
the error budget, which is proved in the reading, not computed. It passes all 768 corners at α = 2.253 Ry; after the loss and the local part are taken off, the reader states λ₅ ≥ 2.20505 Ry.
We ran it as it stands on the same trial file: 768 of 768 corners pass, and the smallest pivot is 0.35894306, as in the reading (100 s on a busy machine). That is a repetition by us, not one more check. Our claim stays 2.2037 Ry.

No person outside the team has read any of this. The changes made after the reading have been read by nobody but us.

**To change when the record is made again.** These sentences stand in files whose hashes are in the record, so they are left as they are:

- `diamond_gap.py`, top: of the record, "no program reads it". Right is: the proof reads no record; the tests do.
- `diamond_model.py`, `read_trial`: for the fields of the energy "type, shape, range and finiteness are tested". Of `u` only type and shape are, as said above.
- `diamond_gap.py`, `--record`: it should refuse the path of the trial file. Now it writes over that file, after reading it; so do not give that path.

## Assumptions

- The statements of the notes: Lemmas 6' and 7 of the general note, Theorem 1 and Lemma 1' of the projector note, Lemmas D1 to D3, and the bounds of [the argon table](../gaproute_bands/GAP.md#bounds-in-the-code-that-are-in-no-note) that are
  not replaced above (1 to 7, 11 to 15).
- (A1) to (A5) at the top of `../gaproute_bands/gap_floats.py`: binary64 with rounding to nearest, conventional matrix products in numpy's BLAS. numpy's and scipy's eigenvalue routines only make guesses.
- python-flint, the interpreter, and that the program was run as it is. A record is a report of a run; here the trial file is in the repository, so the run can be repeated.

## Sources

Carbon GTH-PADE-q4 and the lattice constant: see the sources of [`../gaproute_general`](../gaproute_general/README.md#sources) (PySCF's copy of the CP2K table, read 2026-12-31; Paszkowicz et al. (2010)) and of
[`../diamond_projectors`](../diamond_projectors/README.md). The bohr is 0.529177210903 Å. No other data is used.
