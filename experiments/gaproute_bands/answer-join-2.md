# Answer to the second reading of the argon join

One line for each finding of [reading-join-2.md](reading-join-2.md), with the numbers of its sections and in its order. We checked each finding against the code before acting on it. We disagree with
none of them. Those left as they are say why. The reader has not seen these repairs, nor the fine run and its texts.

No program and no record was changed: the records hold the sha256 of the programs. What needs a program change is in the README under
[For the next remake of the records](README.md#for-the-next-remake-of-the-records), called "the list" here. Nothing in the reading, and nothing that we met while answering it, makes a printed interval or a printed
gap bound false. "PROOFS 8" is [section 8 of PROOFS.md](PROOFS.md#8-the-join). The model is always fcc argon, a = 10.04 bohr, reduced Hartree-Fock without exchange and correlation. It says nothing about real argon.

"Seen" means: with the check taken out of the program, in memory, the named test fails. [Below](#the-checks-taken-out) is what was taken out.

## The table at the start

| finding | answer |
|---|---|
| 1, the fourth level: sound | nothing to repair |
| 2, formula and coverage of the whole zone: sound | nothing to repair |
| 3, arithmetic of the coarse record: sound | nothing to repair |
| 4, enclosure and slack: sound | nothing to repair |
| 4, "detects every error": wrong | done, PROOFS 8; the docstring of `account` is on the list |
| 5, the earlier findings on mathematics and code: sound | nothing to repair |
| 5, coverage of the tests: gap | done in part, see 5 below |
| 6, the path to `PROVED`: sound | nothing to repair |
| 7, the claims about the coarse run: sound | nothing to repair |
| 7, general sentences and the printed width: wrong | done in README and PROOFS 8; the printed text is on the list |

## 1 to 3. The fourth level, `trial_gap`, the fractions

| finding | answer |
|---|---|
| 1: an independent proof of the bound of λ₄ | nothing to repair. It gives β' − b − 2τ for w⁰; ours loses one τ, for the reason that the reader gives in 2 |
| 2: section 8 agrees, w⁰ and v are both in (W), the full potential loses one τ | nothing to repair |
| 2: degrees, angular grid, rounding, all k and k' | nothing to repair |
| 3: the same fractions for λ₄ and the gap, and the same ends after rounding | nothing to repair |
| 3: the saved ends are 1.85e-22 Ry outside the sums | nothing to repair; PROOFS 8 now has this number, since it limits what `account` can find |
| 3: the two decimals are 1.41275143e-6 Ry apart | done: README has this width, and 9.93345e-9 Ry for the fine run. Both are below the printed widths (`test_the_width_of_the_decimals`) |

## 4. What `account` can certify

| finding | answer |
|---|---|
| the enclosure is right, and no error inwards is allowed with respect to the sum | nothing to repair; PROOFS 8 now states the tests with δ₋ and the upper ends of the terms, and the slack with its formula |
| a missing or doubled e, 8e or 8τ is refused on these numbers | nothing to repair |
| the allowance of the gap half is not derived a second time, and `member` tests a lower bound only of what τ has to cover | left, and said in PROOFS 8 |
| not every omission is found: one inside the padding passes, and so does a doubled charge within s | done, PROOFS 8, "What it does not find". A test shows the first on the coarse numbers: an end moved inwards by half its padding is accepted. Docstring on the list |
| 2ν in place of 8ν in B₀ would pass | done, PROOFS 8. A test of it needs two more numbers in the record; on the list (`join.py:251–286` with `energy.py:646`) |
| wrong inputs defeat any claim about the accuracy | done, PROOFS 8: the account checks the additions, and takes B₀, R, q and the others as they are |

## 5. The earlier review

### Its sections 1 to 6

| finding | answer |
|---|---|
| 1, 2: spectral transfer and energy | nothing to repair |
| 3: short decimals could miss e and 8τ | nothing to repair; for the limit see 4 above |
| 3, 4: a shortened result or +∞ | nothing to repair |
| 3: live references, comparison of summaries, prefix of the verdict, comparison of the projectors at one point | left: these tests cannot check another program in place of ours. PROOFS 8, "What the tests do not show", keeps saying so |
| 5.1, 5.2: energy, shift, residual, density | nothing to repair |
| 5.3, 6: three rounded products | nothing to repair |
| 5.4, 6: squares, count, underflow | nothing to repair |
| 5.5, 6: strictness, angular grid, degrees | nothing to repair |
| 5.6: high part, rank of Z, support | nothing to repair |
| 5.7, 6: symmetry and polynomial tests | nothing to repair |
| 6: tail and coefficients | nothing to repair |
| 6: energy convention, FFT, arithmetic, ν | nothing to repair |
| 6: one sentence in "Degrees" contradicts the rest on X | done: deleted. README now says what is tested on X and why the proof needs no more |
| the degrees, the Taylor constants and the local products, checked by the reader | nothing to repair |

### Its section 7, the tests

| finding | answer |
|---|---|
| arguments of each cell, meshes that are not the region | nothing to repair |
| arguments of the density and of e, the account on the coarse numbers, and the others | nothing to repair |
| the stub accepts one fake vertex, so a missing fourth vertex is not seen | done: `test_every_corner_of_a_cell` and `test_one_corner_that_fails` run the real `Argon.cell`. It must call `vertex` at the four corners in order, with one T, and a failure at any corner ends the run before the energy half. Seen. Lemma 7 itself is replaced there, so this does not test its numbers |
| a duplicate vector with the same size | done: `test_a_vector_twice_and_another_one_missing`. Seen, with both tests in `lookup` taken out. Either one alone still refuses it |
| τ just below the partial sum | done: `test_tau_next_to_the_sum_it_has_to_cover`, a part in 10¹² below and above. Seen |
| `join.py:207`, the lengths, tests nothing after the line above | on the list |
| no test of its own for each input type, byte order, limits, equalities of lattice and scales, identity of crystal and ion, number of bands, shape of the stars and of the constant term, an extra gap row, the exact annulus for τ | not done. Most of these changes are refused by another check as well, so a test would not show which one is needed. The coverage is as the reader says |
| the late edit of v fails in `member` itself and does not show that the comparison of summaries, or the second call of `proved`, is needed; late edits of the projectors; the number of watched calls | not done, same reason |
| single tests of sign, order and positivity, the arguments of the real verdict, the full statement, Gauss orders and geometry in the record | not done. No option of the program reaches them, as the reader notes |
| an end moved inwards by less than the slack | done: `test_a_move_by_less_than_the_slack`, for both ends, δ and each of the five terms, by half the slack. Seen |

### Its section 8, point by point

| finding | answer |
|---|---|
| 1, the fourth level | nothing to repair |
| 2, H and the assumptions; date the sentences about readers | done: README, GAP.md and `notes/claims.md` say which version each reading had |
| 3, overlap need not notice another h | done, PROOFS 8: it "rejects disjoint enclosures". The message at `join.py:180` is on the list |
| 4, the detection claim | done, see 4 above |
| 5, numerical descriptions, the 8³ value | done: README gives the value as displayed and as in the file, with the distance for each, also for the fine run |
| 6, number of atoms, old guard | nothing to repair |
| 7, X is said to belong to the grid values | done: deleted in README |
| 8, a later write can fail | done: README says what happens then. Writing another file and renaming it is on the list (`join.py:383`, `join.py:390`, `energy.py:722`, `energy.py:739`, and the help text at `join.py:13`) |
| 9, common data, another density | nothing to repair |
| limits: the separate energy record and the trial file were not there | nothing to do here. `test_the_record` compares the record of the join with that of `energy.py` alone |

## 6. Can a bad join reach `PROVED`?

| finding | answer |
|---|---|
| no path to it was found, for one process under the assumptions | nothing to repair |
| cover of the zone, and the computation in a cell | nothing to repair |
| the margin of a cell cannot be added to β' | nothing to repair; we do not add it |
| first all k for v', then the other w of (W) | done, PROOFS 8 (*G*) now has this order, since a w of (W) need not have the symmetry |
| what happens after a failed cell | nothing to repair |
| same operator; agreement at W/2 alone would not do | nothing to repair; PROOFS 8 says that only this point is compared, and that the rest is the theorem behind e |
| numbers read from a state directory are trusted | left: it is a printed condition. Now also a premise of (E) in PROOFS 8. Both records were made from empty directories |
| checks on the record: mesh, margins, number of waves | nothing to repair |

## 7. Claims to narrow or correct

### The printed statement

| finding | answer |
|---|---|
| the results for the coarse run are accepted | nothing to repair |
| `join.py:341`: the printed width is that of the exact ends, and the decimals can be farther apart | on the list. For both records the width of the decimals is in README, computed in fractions, and the printed width holds for it too |
| `join.py:350–352`: name w⁰, repeat ≤ and ≥ | on the list; done in README |
| the condition on the state directory comes after both pairs of bounds | on the list |
| "This does not establish the gap at a self-consistent minimizer" | done in README (both runs), GAP.md, PROOFS 8 and `notes/claims.md`; the printed text is on the list |

### PROOFS, section 8

| finding | answer |
|---|---|
| (E) does not follow from λ₅ alone | done: the premises are listed, with the example U = 0 |
| the identity that links section 1 to section 2 | done: written out and checked by us. The answer to the first reading had left it out |
| δ₋, the upper ends, the slack; "however small" | done: formula, its values for both runs, and "however small" is deleted. The slack is called a limit that we chose and not a size of the rounding |
| "would notice another h" | done, see 5, point 3 |
| shared errors *can* escape; some do not | done, with the example of three bands |
| v' is not made from v; the distance test uses the raised bound for v' | done |
| "no enclosure" of λ₄ | done: "no two-sided enclosure" |

### README

| finding | answer |
|---|---|
| one unit holds only on the nonzero modes that are kept | done, at the beginning and in the coarse section. The fine section did not have the sentence. 0.49943 is now "about" |
| 2.9e-17 "without an error bound" | done: 2.83e-17, a bound on the rows that are kept |
| A − ν in the products, H for the exact projectors | done, from the formula to the tables of the arithmetic |
| norms, σ, M without the shift, three columns of the p projector | done |
| X and the grid values | done, see 5, point 7 |
| reproducible files, "a slightly different interval" | done: what we saw in our runs, and no promise |
| an initial test of the path does not protect the last write | done, see 5, point 8 |
| estimates, exact parameters and bounds are mixed | done: a sentence at the beginning, and "about 1.97" for m̄ |
| 1.676e-7 holds for the displayed 8³ value only | done: both numbers are given |
| 18 × 13 × 9 is exact in exact arithmetic only | done |
| limits of the reading: no run, no tests, no trial file | said in README, GAP.md and `notes/claims.md` |

## The checks taken out

Each line is one change of the program in memory, by monkeypatch in the test process. No file was changed.

| taken out | what the tests do |
|---|---|
| the fourth corner in `Argon.cell` | `test_every_corner_of_a_cell` and `test_one_corner_that_fails[3]` fail |
| the one T for all corners (a T made at each corner) | `test_every_corner_of_a_cell` fails |
| the test of τ in `member` | `test_tau_next_to_the_sum_it_has_to_cover[-1]` fails |
| both tests of the vectors in `lookup` | `test_a_vector_twice_and_another_one_missing` fails |
| one of these two, either one | it passes: the other one refuses the file |
| the test of the lower end, of the upper end, of δ, of the terms (four changes) | `test_a_move_by_less_than_the_slack` fails each time |
