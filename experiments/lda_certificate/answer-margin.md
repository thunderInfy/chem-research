# Answer to the attack on the helium LDA margin

The attack is [attack-margin.md](attack-margin.md). It had `margin.py` and `level.py` as they were before the repairs below, and it has not seen the repairs.
We checked each finding against the code before acting on it. We disagree with none of them.

**The published numbers were not affected**: ν = −0.738168, κ ≥ 0.593815, κ_P ≥ 0.148453, β ≤ 31.6226 Ry, for the frame with sha256 `6e5d7b01…`. We know this for four reasons.

- The attack ran the old program on the fixed file. It got every field of the record again, but for time and memory. It found the derivation and the arithmetic of this path sound.
- The two ways to a false record were not taken. The density in the old record has the digest that the frame gives when nothing changes (`dfa388b6…`), so the file was the same at each reading.
  The command line has no option for the wrong factor 4/3.
- No density was brought from outside: `conditional_on` was empty. The sum b in `level.py` was exact, since `margin.py` computes it from the same integers.
- The full run of the repaired program gives the same four numbers in all printed digits, and the same parts, density digest and floats
  ([margin-he-fcc-exchange.json](margin-he-fcc-exchange.json)). Only time, memory, the hashes of the changed programs and the new field `proved` differ.

All energies are in Ry. "Test" is a test in `tests/test_lda_margin.py`, if no other file is named.

| finding | agreed | what changed, and where |
|---|---|---|
| The frame file is read three times. If it changes in between, a false κ_P is printed without a condition | yes | `margin.prove` reads it once. The contents and the digest go as arguments into `density_of` and `cuberoot_input.frame(given=...)`. Test: `test_the_file_is_read_once`, another valid frame takes the place of the file after the first reading |
| `check.load` and `cuberoot_input.write` are replaced globally for a while | yes | gone, in `margin.py` and in `frame_make.cube_root_input`. Test: `test_the_source_line_of_a_density` |
| `prove(..., local=4/3)` says proved=False, but `record` writes "proved_Ry": κ and β are false | yes | `record` refuses any result whose flag is not `True`. The record has the field `proved`, taken from this flag alone. `residual_bound.py omega` refuses a margin record without it. Tests: `test_no_record_without_a_proof`, and `tests/test_lda_omega.py` |
| An external density is accepted on a part of a free text, and the line "condition (1) holds" does not name the condition | yes | the option `--density` is removed. The density is always made from the frame that was read. Test: `test_the_command` |
| `level.py` accepts a sum b that is too small by a factor 1 + 2⁻⁶⁰ | yes | `level.prove` computes b from the integers. `pot.b` is not used there. Test: `test_b_is_not_an_input` |
| "There are ν, κ > 0": ν is negative | yes | notes/lda-certificate.md, (H2): a real ν, and κ > 0 |
| κ is the share of the margin only up to the rounding of ν | yes | said in the header of `margin.py` (point 5), in `divide` and in the README. The bounds belong to the rounded ν, so nothing else changes |
| A ν with seven digits is printed with six, next to bounds proved for the other one | yes | the exact fraction is printed and recorded. The decimal has all its digits, or is marked "(rounded down)". Test: `test_nu_is_exact` |
| c has two meanings in the header | yes | `margin.py` has c in Ry only, and says once that the note and `cuberoot.py` have it in Hartree |
| "top of v_H" is the top of P(T + v_H)P | yes | the log line of `margin.py` |
| The norms of the off-diagonal part are those of the cut operators. For the true J, e is missing | yes | header, point 4. Lemma 1 was applied to the cut operator and used them correctly. The names in the record (`norm_QJ_pP_upper`) did not change |
| sup of x must be over space, not over the coefficients | yes | header, point 1. The program used the bound over space |
| `gap_lemma7.vertex` says that s also bounds the lowest eigenvalue of A. With F = diag(5, 1), s = 4.95 and A = [1] this is false | yes | not changed: other proofs rest on this file. The proof needs only A > 0, and that is tested. The sentence should be corrected at the next change of that file |
| The record has τ and ε of J, the proof uses the larger of those of H and J | yes | the record has the maxima. They differ by about 8e-15 Ry for τ, and not at all for ε. Test: `test_the_command` |
| The memory is in GiB, not GB | yes | the field is `peak_GiB` |
| A float comparison that fails costs the record | yes | the record is written before the comparison starts, and again after it. If the comparison fails, `float_Ry` says so. Test: `test_the_command` |
| The comparison with `LOCAL_J` cannot find a wrong value of `LOCAL_J` itself, and there is none for `LOCAL_H` | yes | no change in the program: it has to take the two factors from the note. `test_potentials_and_beta` compares the potentials with floats that have their own 4/3, 20/9 and c |
| The error of the density coefficients in V_H has no field of its own in the record | yes | not changed. It is in `operator_error_upper`, and is 4.4e-6 Ry by the attack |
| α in `level.py` contains τ, which is not needed there | yes | not changed: it costs 3e-8 Ry and is on the safe side |
| A NaN in the frame, a missing cell, an exception in the density | sound | nothing to repair |
| The derivation, the operator error, the frame, Lemma 1, the level step, the arithmetic | sound | nothing to repair |

## The other arguments for tests

`q2`, `grid`, `steps`, `gap` and `p` of `margin.prove` cannot lead to a false record. They choose how much is lost, and the loss is bounded in each case.

- `p` is a proposal, whoever makes it. The program checks its waves, its symmetry and p > 0. `cuberoot.py` then bounds the distance of p³ from ρ̃, and this bound goes into e. A bad p gives a large e or a refusal.
  `test_faults_in_the_inputs` has a p that is too large by 1 %.
- `gap` has the mesh, the two radii and the cells. The cells are checked to fill the zone without a hole. The radii choose the blocks of Lemma 7, and every wave outside the blocks is in the bound of the rest.
- `q2`, `grid` and `steps` are the number of waves of p and the numbers of grid points. The tail and the loss between the points are added.

`local` is the only one that changes the operator.

## The same two faults in `residual_bound.py`

The attack did not look at this program. We looked for the same faults.

- **Reading twice: no.** The frame and the polynomial p are read once each, and every part works on these contents.
- **Believing a file: yes.** With `--state DIR` the program took sums from files of an earlier run. It compared their labels, but not their numbers, and the record still said `"conditional": false`.
  The option is removed. A full run took 5 CPU minutes before the repair, so nothing is lost. The published record did not use it: its list of parts read from files was empty. A new run without the option gives the same numbers in every field, but for time and the hashes of the two changed programs.
  Test: `test_no_parts_from_a_file` in `tests/test_lda_omega.py`.
- **`omega` believes the records it reads.** It computes ω from the numbers in the residual record and from κ and β of the margin record. It cannot know that they are true. It now refuses a residual record of
  another program, in other units, with a missing part or with a wrong sign, and a margin record that is not marked as proved. Its own record says that it computed none of these numbers again.

## Why there is no `--density`

Making the density takes 112 CPU seconds, measured on a busy machine. The full run took 595 before the repair and 674 after it, of which 318 are the proof. This is a small price for a record without a condition, so the option is gone.

## The independent calculation in the attack

The attack wrote its own program in floats and compared the spectra of H and J at two points k, with up to 2,852,531 waves. All its values are on the safe side of our bounds, and from the smallest to the
largest basis they change by less than 5.1e-8 Ry. This is a numerical check at two points. It proves nothing, and it has no error bound of its own.

| in Ry | k = (.560584, .482216, .142200) | k = (.960000, .316224, .029376) | our bound |
|---|---:|---:|---:|
| second level of J | 0.874218 | 1.029276 | ≥ 0.689375 |
| lowest level of H | −0.922393 | −0.897415 | ≤ −0.886621 |
| lowest level of QJQ + ν on Q | 0.125172 | 0.290649 | ≥ −0.144353 |
| \|QJP\| | 0.377499 | 0.369502 | ≤ 0.405722 |

k is in units of 2π/a. The β that the sampled potential asks for is 31.131788, and ours is 31.6226.
