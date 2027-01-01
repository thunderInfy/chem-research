# Answer to the reading of the argon join

One line for each finding of [reading-join.md](reading-join.md), with the numbers of its sections. We checked each finding against the code before acting on it. We disagree with none of
them. Those left as they are say why. When this was written the reader had not seen these repairs. Later they were read in a
[second reading](reading-join-2.md), which asked for more changes: [answer-join-2.md](answer-join-2.md).

"Seen" means: with the check taken out of the program, in memory, the named test fails. There were 24 such changes, and each was seen.
`test_the_account_with_the_numbers_of_the_coarse_run` was not tried in this way itself. It needed the new record; it puts the same errors as `test_the_account`, which was tried, to the same function.

## Findings without an error (1, 2, 4, 5.1, 5.2, 5.5, 5.7)

| finding | answer |
|---|---|
| 1, 2, 5.1, 5.2, 5.5, 5.7: sound | nothing to repair |
| 2: the identity that links the functional to section 2 | not copied into PROOFS; the two steps are there separately, and the reading keeps the identity |
| 4: the repeated cell loop is sound | left as it is; the loop of `join.py` stops at the first cell that fails, and README now says so |

## 3. What join.py checks

| finding | answer |
|---|---|
| the balls of the account overlap also without 8τ in an end, or without e in β | repaired: `join.account` works in exact fractions of the ends of the balls and compares in one direction. On the numbers of the coarse run it refuses a missing e, 8e or 8τ (`test_the_account_with_the_numbers_of_the_coarse_run`). `energy.py` writes the exact ends in the field `exact` |
| τ of the energy half is compared with a part of its tail only | left: a directed test of a part. The whole tail is proved in `energy.tail`; PROOFS 8 says which part is tested |
| B₀, R, q and the other parts are not computed a second time | left, and said in PROOFS 8: the account checks the additions. A second computation would be another energy program |
| rows, count and verdict shortened together would pass | repaired: `join.proved` makes the mesh again and compares every recorded call and every row with it, before and after the energy half |
| higher Taylor coefficients, vertex matrices and the use of α, β, ν inside the halves are not compared; an edit undone before the second comparison is not seen | left: that these are right follows from the code of each half and its proof. PROOFS 8, "What the tests do not show" |
| the second comparison is of summaries, not of copies of the arrays | left: the second call makes every test again on the arrays as they are then, and that is what sees a change |
| a stored slice with a wrong number changes the interval and is not seen | left: the program prints the condition on the state directory. The published records are made from an empty one and list no part that was read |

## 5. PROOFS.md

| finding | answer |
|---|---|
| 5.3 underflow carried through the later factors | repaired in PROOFS 3: the argument is written out with D and R₀; "≤" and not "<". The constants of the program are unchanged and suffice. Docstring of `taylor.py` too |
| 5.4 the number of squares passed is an upper bound | repaired in PROOFS 4 and the docstring: 468,645 squares, 937,295 passed |
| 5.6 "below 2⁴⁸" can be an equality | repaired in PROOFS 6: at most 2⁴⁸, with the case that attains it; int64 holds it |
| 5.6 the norm over all G diverges | repaired in PROOFS 6: the sum is over the support of the error, 0 < \|G\| ≤ 2K. Z may have fewer columns than C, also said there |

## 6. Follow-up to the first reading

| finding | answer |
|---|---|
| row 2, division by (1−u)³ with the additive errors | repaired with 5.3 |
| row 8, strict ">" in `energy.top_level` | the docstring now says "≥", and that for one row the result can be the eigenvalue itself. The code is unchanged: the strict test is the one on μ |
| §8.6, the old density guard | repaired in README and in the docstring of `energy.density_distance`, with the reader's counterexample |
| §7, the sentence on the number of atoms | repaired in README, see 8.6 |
| §8.2, the radius of B₀ | repaired in README: the printed radius includes the rounding to decimals |
| §8.5, what an interrupted run repeats | repaired in README: also the searches and transforms of the finished wedges |
| state carried to another numerical environment | README: start from an empty directory there. The key of the directory has no library versions; not added, since the records are made without reuse |
| §8.7, rounded differences | "about" in README |

## 7. Checks that could disappear

| lines in the old join.py | answer |
|---|---|
| 60–64, 256: byte order, set of keys, crystal, types of the fractions | no new tests: they repeat what the readers of the file refuse |
| 69–81: mesh, settings, arguments of each cell | `test_every_call_of_a_cell` compares the ordered arguments with a mesh written out in the test; `test_a_mesh_that_is_not_the_region` refuses a short mesh with consistent counts. Seen |
| 86–88, 273: rows | repeated and exchanged rows of the right number, also renumbered, and a row marked failed. Seen. That `proved` is called a second time at the end has no test of its own |
| 120–127: argument and returned object | `test_an_argument_changed_and_not_the_result`, for the integers and the cutoff. Seen. No test for the shapes alone: a wrong shape also fails the comparison that follows |
| 133–138, 186, 204–205, 217–218: each vector once | no new tests. The length test at 186 says nothing new, as the reader notes; left, it does no harm |
| 148–161: each equality of the operator alone | no new tests: the lattice, the ion and the channels are each changed in a test, but not every equality of a group by itself |
| 171, 183: shapes | no new tests, as above |
| 208–211: τ just below the tested sum | no new test; only a τ that is much too small is tried |
| 224, 271: one call for each watched function; equal summaries | no new tests |
| 237–248: arguments of e, terms, β, ends | `test_the_arguments_of_e` and `test_the_account`. Seen |
| 274–275: hypothesis and digest after the energy half | `test_another_hypothesis_or_digest_after_the_energy_half`. Seen |
| a late change of the projectors | no test; the late test changes v only, as before |
| decimals changed, rational ends kept | `test_the_account`: each decimal on the wrong side, and too far out. Seen |
| `test_the_record` leaves out R, q and the statement | it now compares all exact balls with those of `energy.py` alone, and the verdict with the statement made again from the record. It compares two files, as before, and computes nothing |

## 8. Statements

| finding | answer |
|---|---|
| 8.1 the fourth level | accepted: λ₄ ≤ ν − μ/(1+ε) + e, proof in PROOFS 8. `join.trial_gap` computes it, and the program prints it with the gap above it, for v and for w⁰ (+τ). Texts corrected in the program, README, PROOFS, GAP and claims. It is the gap of the trial operator, not of a self-consistent minimiser and not of real argon. The bound for every w in (W) is stated in PROOFS and not printed |
| 8.2 H is not defined in the final statement; assumptions; "no outside reader" | repaired: the statement defines H, the cutoff and the rounding, and points to (A1)–(A5) in `gap_floats.py`. The sentence about readers is out of the program and its test, and in README and claims.md |
| 8.3 cut of v', nearest rounding, self-adjointness, the test of the root, "all rows" | repaired in PROOFS 8 |
| 8.4 strength of the account; "at most" of a rounded number | repaired, see 3; `join.upward` rounds up. Seen |
| 8.5 numbers of README | repaired: β is 0.066345 minus e, the margin is "at least", the width is rounded, safe bounds are in `exact`, the orders 18, 13, 9 are enough and not shown to be needed, 1.677e-7, the direct value just outside the displayed radius |
| 8.6 number of atoms, old guard | repaired in README |
| 8.7 random numbers, equal runs, restarts | repaired in README: a random vector occurs in a check that can only refuse; that two runs agree exactly is an observation and not a theorem |
| 8.8 "every cell"; exit codes; the record path; threads; GiB | repaired: the trial file as the record, also through a link, and a path that cannot be written are refused with exit code 2 before the computation (`test_a_record_that_cannot_be_kept`, seen), also in `energy.py`; exit codes 0, 1, 2 in README; `peak_GiB`. Threads: in the join `core.py` sets one BLAS thread, the setting of the gap half has no effect; GAP says so, the code is unchanged |
| 8.9 the identical density is a rule of the join and no necessity | repaired in GAP |

## Found on the way

The recipe of README for the trial file does not give the file with the recorded sha256. The self-consistent run ended normally, but its output has another sha256 than README's, and its density
differs by up to 3.5e-7 in a coefficient from an older copy. We stopped there and used the recorded file, whose sha256 is the one in README. The interval is a statement about E proved from that file, whatever way
it was made; only the way to make it again is not exact. README says so.
