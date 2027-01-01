# Projector bounds for diamond by the gap route

The curvature C₂ of the nonlocal potential, and the error e of its Taylor polynomials, for two carbon atoms per cell. The proofs are in
[`notes/gap-route-projectors-diamond.md`](../../notes/gap-route-projectors-diamond.md). This is not a checker of a crystal: it evaluates
theorems for one set of parameters of a model (reduced Hartree-Fock, GTH-PADE).

| file | what |
|---|---|
| `bounds.py` | both bounds in ball arithmetic (python-flint, 192 bits). It loads a private copy of [`../gaproute_projectors/bounds.py`](../gaproute_projectors/bounds.py) and replaces what depends on the second atom |
| `record.json` | its output; upper bounds are decimals rounded up, lower bounds rounded down |
| `samples.py` | direct evaluation at sampled k, ξ and f in 80-bit floats; shares no formula of the proof, and encloses nothing |
| `samples.json` | its output, with the ratios bound / largest sample |
| `reading.md`, `reading.md.clean.json` | the report of a clean-room reader, unchanged, and how that session was run; it is about the versions of commit bfa09e8, before any correction |
| `../../tests/test_diamond_projectors.py` | the bounds against samples, errors made on purpose, the record |

    uv run python experiments/diamond_projectors/bounds.py --write
    uv run python experiments/diamond_projectors/samples.py --write
    uv run pytest -q tests/test_diamond_projectors.py

80-bit floats need a machine where `numpy.longdouble` has them (x86).

**What is trusted:** the proofs of the two projector notes, the two `bounds.py`, and FLINT. A language model of another family has read the diamond
note and program once (below). It did not run them, and the changes made since have been read by nobody but us.

**Parameters.** They are those of [`../gaproute_general/floats.py`](../gaproute_general/README.md), whose README names the sources; a test compares
them. On 1 January 2027 we looked at the entry `C GTH-PADE-q4` again, in the
[CP2K table](https://raw.githubusercontent.com/cp2k/cp2k/master/data/GTH_POTENTIALS) and its
[PySCF copy](https://raw.githubusercontent.com/pyscf/pyscf/master/pyscf/pbc/gto/pseudo/gth-pade.dat) (both branch master), through a tool that
quotes a page. Both have

    2
     0.30455321    1     9.52284179
     0.23267730    0

that is, two channels: l = 0 with radius 0.30455321 and one projector, h = +9.52284179 Hartree; l = 1 with a radius and **no** projector. The
header of the table calls the last numbers "coefficients of the non-local projector functions" and states no sign convention. We read them as
h in V_nl = Σ p h p\*, as for argon, so h > 0 and the potential is repulsive.

## The reading

On 1 January 2027, 16:54 to 17:03 UTC, a clean-room Codex session (gpt-6.3-astra, effort high, codex-cli 0.177.3, web search off) got the
diamond note, the argon projector note, the general note, both `bounds.py`, this README and `record.json`, as they are in commit bfa09e8, and
nothing else from us. Of its 25 tool calls two are marked as naming a path outside its folder; both are regular expressions of `awk` that look
like paths, and no file outside was read. Its report is `reading.md`, sha256
`80cd8df00383b57692f93fb7c9da02d2ab1deaac2b6622373a686da8a1504254`. In `reading.md.clean.json` local paths are shortened, the files are named by
their commit, the field that says who started the session names only the team, and the prompt is left out (its hash is there); the rest is
unchanged.

It was asked to compute samples of its own before it read our proofs and numbers. It reports one exception: "The excerpt also showed the first
line of Theorem 2 through the definitions of S and N². I saw no bound or program before computing these numbers."

**Result.** Lemma 1', Theorems 1, 2 and 2', section 4 and the program are sound, the last for the numbers it reports. The reader proved C₂ = 1.7665430, the table of e, both rooms for
rounding and the passing K_p again with its own decimal intervals, and found no violation in 120 curvature and 480 error comparisons with changed
parameters. No number of `record.json` changed after the corrections. We checked each finding, agree with all of them and reject none:

| finding | what was done |
|---|---|
| WRONG: a bound for level n+1 at each mesh point does not suffice; the lemma needs one subspace per cell | confirmed with the reader's example: level 5 is above 43.4 Ry at the six points of m = 1 and 0.05 Ry at k = (1/4, 0, 0)u. The margin in section 2 is now that of the common test, and the conclusion from the gap is removed. A test has the example. One clause added in each of the two other notes, where the gap was compared with the loss |
| WRONG: h₀r₀² is 1.766537770164…, not 1.76653773… | corrected; exact product in a test. The difference to C₂ is 5.23e-6, and is the slack of the bound, not the effect of the second atom |
| WRONG: the curvature samples lie below the largest second derivative | confirmed. They are second differences with step 1e-3, at k = 0 too small by 0.0819 step². `samples.py` now also takes the derivative itself and a list over the step; on the axis at k = 0 it gives the reader's 1.766537780961 |
| WRONG: "the matrix cannot be made real" | sentence removed, the real form described and tested. The proof stays with the 12 × 12 form |
| the real columns of section 4 lack Ω^(−1/2) | restored |
| expanding e^(−ik·r_a) too is not worse everywhere | said in section 1; a test has the two cases of equality |
| both atoms at one site double the values of one atom, not exactly those of two sites | said in section 5, with a test |
| omitting the terms between the atoms from C₂ can be seen at k = 0, if the comparison is tight | true for the exact level (1.08e-8), and in a test. Not for our program: it rounds up in steps of 1e-8 and still gives 1.7665378 without them, above every sample. The note says both |
| GAP: an upper bound above the target one step below does not prove that the formula fails there | the note says what our program shows, and cites the reader's lower bounds as the reader's |
| "d = 10 passes too" needs its rule and cutoff | Theorem 2' from K_p = 27, Theorem 2 from 29 |
| the largest sample depends on which of the equally distant corners is taken | `samples.py` takes all six: 9.98e-14 at W in place of 9.1e-14 at O for (11, 28). The ratios in the note follow |
| the default tail of `scalar` and the default target of `room` are the argon ones | replaced in the private copy, with a test |
| other argon functions in the copy do not hold for diamond | each of them raises an error when called, with a test; the argon ALPHA is removed from the copy |
| the cache of the shell counts ignores the lattice constant | it is in the key now, with a test |
| the room for rounding should be proved positive before it is printed | `least_room` does, with a test at (10, 28), where one room is negative |
| a comparison that is not decided looks like a failure in `passes` | it raises an error now, with a test |

**What it did not cover.** It could not run `bounds.py`: python-flint, mpmath and NumPy were not installed there. It did not see `samples.py`, its
output or the tests. It did not check the parameters against the published tables, any rounded coefficients, the symmetry of v and s in a
certificate, the gap in floats, or anything about a gap of diamond, and it used only section 3 of the general note. We did not repeat its
comparisons with changed parameters or its lower bounds. It has not seen the present text or program.
