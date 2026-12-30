# Attack on the moving-frame checker for ignition delays

**The hole found here was repaired on 2026-12-29. A second one, in the reader, was found later and repaired the same day** ([the reader after the repair](#the-reader-after-the-repair)). The rest of this note is the record of the attack and describes the checkers as they were then.

- *Finding 1, the hole.* `check.py` and `check_frame.py` open the certificate, the mechanism and the thermo file once each (`src/chemcert/source.py`). The hash, the parser
  and the printed remarks get the same bytes. The pipe of `attack_two_readings.py` now gives UNKNOWN. The checkers of balances and of collision
  rates and the survey had the same pattern and are repaired in the same way.
- *Finding 2.* The reader (`src/chemcert/reader.py`) refuses a coefficient of M other than 1 and names the line.
- *Finding 3.* A worker process that dies ends the run. At first the answer was UNKNOWN with exit code 1; since 30 December 2026 it is an internal error, exit code 3, without a verdict. `tick` may be at most 1000 and the exponents at most 10 000 (in our certificates: 100, and 141 to 203).
  MemoryError and RecursionError give UNKNOWN. If the C library behind python-flint cannot get memory it may end the process instead: no verdict then, but with one process also no UNKNOWN.
- *Finding 4.* The printed width is not below the difference of the printed ends, and the margins are labelled as plain doubles, not certified.
- *Finding 5* is still assumed, and `validated-ignition.md` now says so.
- *Base64.* The frames are accepted only in the spelling that `b64encode` gives. Before, "AAAA" appended to the text passed on one machine and was refused on another. The Python version is not the
  reason: 3.12.15, 3.13.16 and 3.14.8 all refuse it after a "=", and all accept it where the text has none. Whether there is one depends on the length of the compressed frames, and
  that changes with the processor, because the test computes them in floats (2124, 2184 or 2280 bytes with three OpenBLAS kernels here). That this happened on the other machine is inferred, not tested.
- *Sentences.* The table below was checked against the code and `validated-ignition.md` was changed. The jump in lines 105 and 201 is exactly 0 for methane too.
- *Methane.* Forged versions of that certificate were tried later: section "Forged methane certificates". f and J for GRI-Mech 3.0 are now compared, in `validated-ignition.md`, section 4.
  `attack_cantera.py` takes the differences for J at slightly other amounts than in the table below (by 1e-21 mol/cm³), so its J values are not the same digits (7.8e-11 to 1.4e-9 now).

No bound, inequality or rounding was changed. The reruns with the repaired checker are in `validated-ignition.md`, section 4.

**One hole, and it is not in the mathematics.** `check_frame.py` opens the mechanism file twice, once for its SHA-256 and once for the reactions.
If the two readings differ, it prints VERIFIED for a mechanism that it did not use. A named pipe does this every time, without a race. With
ordinary files that nobody changes during the run, no attack made it say VERIFIED for something false.

The committed certificates are not affected: the reruns below used ordinary files. The hole should still be closed, by reading each file once
and using the same bytes for the hash and the parser. We did not change the checker.

Labels: *proven* (by reading the code), *tested* (we ran it), *guess*.

## Reruns

| Certificate | Verdict | Interval, s | CPU time |
|---|---|---|---|
| Hydrogen, committed | VERIFIED | [7.82903318798869796546342e-05, 7.82903318798869796546503e-05], inside the expected one | 69 s |
| Methane, GRI-Mech 3.0, SHA-256 `c98f37c1...a40205` as expected | VERIFIED | [1.10020155838986887224850e-03, 1.10020155838986887224882e-03], the expected one digit for digit | 4663 s |

This is the same checker on the same files. It shows that the result can be reproduced, not that it is correct.

## Attacks

"Known" is a small problem with an exact solution (delay ln 2), "cubic" one whose exact path crosses the threshold three times. Tests are in
`tests/test_vign1_attack_frame.py`.

| Attack | Expected | Result |
|---|---|---|
| Mechanism file that differs between hash and parser | rejected | **VERIFIED, false** (finding 1) |
| Hydrogen path, frame and interval for a problem with one number changed: two rate constants, T0, pressure, n2, rise; 1e-3 to 1.5e-22 relative (10 false claims) | rejected | all rejected; of two true ones, one passes |
| Known problem, certificate unchanged, rate or start changed by ±2^-20 to ±2^-51 | rejected when false | rejected from 2^-48 up; 2^-51 passes and is true |
| Interval moved by 2 widths, with S, tube, floor, aim, order free (14 choices, 1e-300 to 1e300, denormals) | rejected | rejected |
| Second or third crossing given as the first; a maximum that only touches the threshold; a ≥ b, b beyond the end, rise ≤ 0, chain without its first piece; tube across the NASA breakpoint | rejected | rejected |
| P singular between the five points but not at them; 250 random P against samples | rejected; bounds hold | rejected; hold |
| P times a constant matrix, columns mixed, products beyond 64 bits | true claims only | true claims only |
| About 195 forged files: every field with wrong type, sign, size, length, NaN, infinity, 10^400; pieces and cuts missing, doubled, reversed; bad encodings | rejected, or the same true interval | as expected |
| Repeated JSON names, unknown fields | printed claim is the checked one | yes: the last name counts, unknown fields are ignored |
| `up` near overflow, underflow and denormals | never below the exact value | holds |
| Proposals for w: falling, zero, negative, NaN, infinite, a little too flat (11 kinds); no w at any depth | rejected | rejected |
| Halved steps, replayed with exact fractions | no gap, right h, w never falls | holds |
| `python -O`; `--jobs 2` against 1, known problem and hydrogen | same verdict, same interval | the same, digit for digit |
| Worker process killed | no VERIFIED | no verdict, but the program waits for ever (finding 3) |

The second engine also moved one coefficient of T by 2^-141 K: that passes, rightly, because the path is still a valid centre.

**What came closest**, apart from finding 1. The hydrogen certificate for a mechanism whose prefactor of h+o2 = o+oh is larger by 1.5e-22 of itself. That
moves the delay by 1.3 half widths, just out of the interval, and it is rejected at the event. A change of 2e-23 leaves the claim true and is
rejected as well, so the bound is not sharp there. Reproduce: `uv run python experiments/vign1/attack_neighbours.py` (about 25 CPU minutes).
It replaces the checker's rule for *where* to split a part, not its bounds, because the original rule splits in vain for 20 minutes per
problem. A first version did not split at all and rejected even the unchanged problem; we discarded it.

## Findings

1. **Hash and parser read the file separately** (tested; makes a false claim pass; needs a pipe, or a file that changes during the run).
   `check.py:61` hashes, `check.py:68` opens again. The certificate file is also read twice (`check_frame.py:496` and `:516`), so the printed hash of
   the certificate can be wrong as well. Reproduce: `uv run python experiments/vign1/attack_two_readings.py` (it prints VERIFIED,
   7.829e-05 s, with the hash of a mechanism whose prefactor of h+o2 = o+oh is doubled and whose delay is 4.571e-05 s by Cantera; as an ordinary file
   the same mechanism is rejected). Test: `test_the_hash_is_that_of_the_mechanism_used`, `xfail(strict=True)`.
2. **The coefficient of a third body is dropped without a remark** (tested; can mislead). `h2+0.5m = h+h+0.5m` and `0m` are read as `+m`; `2m` is
   rejected. Cantera's converter reads all three as one collider. The files we use have no such line, so this is about the words "exactly as
   printed". Reproduce: `pytest tests/test_vign1_attack_frame.py -k third_body`.
3. **Some inputs end without a verdict** (tested, except the last). A killed worker leaves `--jobs 2` waiting for ever, and `tick = 10**400` fills the memory.
   MemoryError and RecursionError would give a traceback instead of UNKNOWN (by reading). None of these prints VERIFIED.
   Reproduce the first: `pytest ... -k process_that_dies`.
4. **Printed numbers** (proven; cosmetic). The margins are plain doubles, not certified; the decisions use balls. The time given for a margin is
   the start of its subinterval. The printed width, 1.60e-26 s, is less than the difference of the printed ends, 1.61e-26 s (rounding).
5. **Arithmetic that is assumed** (proven that it is not checked; no failure found). `up` needs gradual underflow and a correct `nextafter`. A
   process with denormals flushed to zero would break it (guess).

## The five questions about the code, and halving

Both readings agree: (1) the parts cover [0, b] without a gap, by integers, and each starts from the bound of the one before plus the jump;
(2) w is checked by the inequalities alone, so a bad proposal can only cause a rejection; (3) the *first* crossing is enclosed, and later ones
are not excluded by the verdict; (4) rate constants are exact fractions, falloff and efficiencies included, except for finding 2; (5) not
checked: findings 1 and 5, and that the problem in the certificate is the one the reader has in mind.

Halving (proven and tested): the position is an integer on a grid of 2^12 units per full step. A failed attempt changes only the depth. An
accepted step moves on by the length that was checked, and the end must be met exactly. w is replaced only after all checks of a step.

## The proof, and the note against the code

The second engine found no wrong inequality and no bound in the wrong direction for the checks 1 to 6. Each holds on the whole part, not only at
sample points. In check 3 the code asks for more than the note: |I - VP| < 1/2 instead of 1. Sentences in `validated-ignition.md` that should change, by line:

| Line | Says | Should say |
|---|---|---|
| 13, 238, 428 | not attacked by a second engine | attacked, see here |
| 34 | rise ≤ 0: "nothing to wait for" | true for 0; a target below T0 may be reached later or never. The check is right |
| 48 | list of trusted parts | add NumPy doubles with gradual underflow, and that the files do not change during the run |
| 54 | positive heat capacity is needed and checked | the code checks that it is not zero, which is enough |
| 105, 201 | only x(0) has a jump, its rounding | for hydrogen that jump is exactly 0 |
| 114 | "depends linearly on A" | affine: there is also -P⁻¹P'. The conclusion holds |
| 203 | 10 times wider than needed | 8.6 times, by the second engine's calculation |
| 228 | raises w by an amount that looks only at M_ii | the size of the residual, which depends on the coupled system, enters too |
| 234 | the longer step is tried again after both halves | the longer *length* is, from the next position |
| 255 | rejects certificates with a changed coefficient | those tried; a small enough change is harmless and passes |

**Wording question.** The note is right. The code divides (w' - (M w + g)) by |w'| + |M w + g|, so 7.3e-10 is about 1.5e-9 of w'.

## f and J against Cantera

Constant volume, five states on the hydrogen path. Both use R = 8.31446261815324 J/(mol K) and 1 cal = 4.184 J; ours counts in mol/cm³,
Cantera in kmol/m³. Here also the amounts of the base species, the energy and the derivatives come from Cantera alone. J is relative to the
largest |J_ij x_j| of its row and is limited by the difference quotients. Reproduce: `uv run python experiments/vign1/attack_cantera.py`.

| t, s | 6.5e-11 | 2.9e-08 | 2.8e-06 | 5.7e-05 | 7.8e-05 |
|---|---|---|---|---|---|
| T, K | 1100.00 | 1100.00 | 1100.00 | 1100.69 | 1497.55 |
| f | 5.9e-14 | 1.2e-15 | 1.0e-14 | 5.3e-15 | 1.6e-13 |
| J | 8.9e-11 | 8.0e-11 | 2.8e-10 | 6.5e-10 | 1.4e-09 |

No finding. A first version differed by up to 49 % in the T column; that was our error (Cantera sets negative amounts to 0 without a message).

## Forged methane certificates

**A second hole, this time in the reader.** `check_frame.py`, unmodified, printed VERIFIED for a mechanism that it had not read completely. Inside
REACTIONS the reader took a line that starts with SPEC or SPECIES for a list of species, so it dropped the reaction and gave no remark.
None of the other forgeries that got an answer passed. That is not a proof that the checker is sound: many got no answer or were not run.

*The false VERIFIED* (tested, one full run). In GRI-Mech 3.0 (methane, 1 atm, 1500 K) we renamed N2 to SPEC in the mechanism, the thermo file and the statement, and
added `SPEC +CH4=>SPEC+CH3+H 1.0E+12 0 0.0`. The checker gave the old interval, 1.10020155838986887224850e-03 to ...882e-03 s (width 3.20e-25 s), after 5026 CPU s, and
printed no remark. Certificate SHA-256 03a08664...81af. A line `SPECIES` before an added reaction is dropped in the same way; that one was tested in the reader only.

*How wrong it is.* With the added reaction (N2 not renamed) Cantera gets 3.98468e-06 s instead of 1.10020e-03 s. By this float comparison with Cantera the verified delay is 276 times too
long. The ratio is not certified: `attack_methane.py cantera TRUE.json reaction-added`.

*Two ways to run a forgery.* The command line is the real check, stopped here after 100 CPU s. The driver of `attack_methane.py` is faster because
it uses stored results of the true certificate, so **its result is not a verdict of the checker**. In mode *exact* it repeats the computation of the checker for every subinterval that
the forgery changes and takes the stored result for the others. Mode *favourable* is for forgeries that change every subinterval: some quantities keep their stored value, and |d| is replaced by
its value in the middle of each part, which is not above the bound that the checker must use. A rejection there should be one in the checker too; a pass would say nothing.

*Driver: 28 forgeries, all rejected.* The shifted intervals test the bound itself (exact mode; the bound of |T - p_T| at the end is 3.28e-19 K):

| [a, b] moved by | Rejected because | Missing, K |
|---|---|---|
| one width (3.2e-25 s), later / earlier | T0 + rise may be reached before a / may not be reached at b | 3.7e-18 / 3.7e-18 |
| 1e-20 s, later / earlier | the same | 2.4e-13 / 2.4e-13 |
| 1e-9 s, later / earlier | the same | 1.5e-2 / 2.4e-2 |
| a = b = the old a; the middle; the old b | not reached at b; reached before a; reached before a | 3.7e-18; 1.5e-24; 3.7e-18 |

So a shift by one width misses by 11 times the bound of T. The other rejected ones:

- exact: a slow ramp added to T that moves the end by 1, 10 or 1000 widths; a tick of 99 or 101; T, CH3 or HCNN moved by 1.1 times its tube from one joint on;
  piece 10 or 120 dropped, repeated or exchanged with the next one.
- favourable: one digit of an A changed; T0 changed by 1e-7 K; 1e-9 of NO added; the time stretched by 1 + 2^-20.

*Command line, exit code 1, rejected:* base species H2 or CO for CH4; a DUPLICATE mark removed; box size 1e-300, 1 and 1e300; floor 0, 1e-300 and
1e300; tube 1e-300 and 1e300.

*Command line, NO verdict* (exit code 137, stopped at 100 CPU s; this is not a rejection): tube 1e-24 and 0.001; aim 1e-300 and 1e300; order 1 and
60; bits 0 and 62; the interval moved later by one width; a = b = the middle. The last two are rejected by the driver only.

*Not tried* (the driver would first need 75 CPU min for its stored results): smaller stretches (2^-50, 2^-66, 2^-69); smaller changes of an A, of the
rise, of the pressure, of T0 and of the amounts, or traces of NO, H and AR; one digit of a NASA coefficient; a dropped duplicate; all 14 changes of
the stored frames 409 and 900.

*Who thought of these.* The ideas come from one model family, except a hint about the reader, which run 4 below gave before it stopped. We asked the second engine twice for more (runs 3 and 4). Its
service stopped both with "This content was flagged for possible cybersecurity risk". So there is NO answer from it on the methane certificate, and we did not ask again in other words.

## The reader after the repair

**The rule now: the reader refuses what it does not understand exactly, and every line is accounted for.** Every line with content has one recorded use; a line with
none or two is an error. A second count knows nothing of sections: lines with "=" against reactions read plus lines named as ignored.
The ignition checkers also refuse a file in which such a line was ignored, and they print the number of species and reactions with each verdict.

**The ignition certificates and the survey of all 13 mechanisms were checked again with the repaired reader, after all repairs of this note: every certificate was accepted and no published number changed.** Until then the earlier verdicts
stood as "verified by a checker with a known reader hole; the files show no such line [inferred]". For the inference: the old and the repaired reader give the same species, reactions and thermo data on all 13 survey files, GRI-Mech 3.0 among them.

*Silent before, refused now* (each with a test in `test_mechanism.py` or `test_reader.py`):

- in REACTIONS: a line that starts with SPEC or SPECIES; `END +A=>...`; `A+M(+M)`, which only the reactor refused;
- `A=B 2 0 0 0`, read as `A=B2` with A = 0; LOW and its like given twice, except PLOG and CHEB;
- a species named REV, LOW or DUP: its efficiency was read as a reverse rate or as falloff data, or the keyword as an efficiency;
- a name with "=" under SPECIES; a second SPECIES section; TRANSPORT and its like in an open SPECIES section, taken for species;
- thermo cards: a tab in card 1, counted as one column; a name longer than 18 characters, cut; text after the END of THERMO.

*Only a remark before, refused now:* a reaction that starts with THER, THERM or THERMO; text after END under SPECIES; THERMO in an open SPECIES section; a thermo card
of a species named END, REAC or REACTIONS, which ended the section and hid all later entries, also with `duplicates` first or last. Reactions after
END keep the remark in the survey, and the ignition checkers refuse them. The other section words were refused before and still are.

*Real files:* only JetSurF 2.0 reads differently. Its SPECIES section has no END (now a remark), and 7 lines with "=" stand after the END of REACTIONS.
The survey names them; an ignition checker would refuse the file as given.

*Comparison with Cantera's converter* (ck2yaml, Cantera 3.2.0; `compare_cantera.py`, `forged_cantera.py`). It is outside every verdict and no checker calls it.
**If the two readers disagree and the difference is not explained line by line, the file gets no verdict from us.** On the 13 survey files nothing is unexplained:
8 have equal counts, the 3 with REV lines are split by ck2yaml (LLNL H2, heptane, isooctane), galway-h2 has a photon reaction that is taken out, and jetsurf has two
HCCOH lines that are taken out. Forged files, reactions read:

| File | Old reader | Repaired reader | ck2yaml, two files | ck2yaml, thermo cards in the mechanism file |
|---|---|---|---|---|
| GRI-Mech 3.0 | 325 | 325 | 325 | 325 |
| `reaction-added` | 326 | 326 | 326 | 326 |
| `nitrogen-named-SPEC` | 325 | refused, line 15 | refused | **326** |
| `SPECIES-before-a-reaction` | 325 | refused, line 449 | refused | refused |

So Cantera sees the reaction that the old reader dropped, but only with the thermo cards in the mechanism file; otherwise it stops with an error.

*Compared field by field* (`experiments/survey1/compare_fields.py`, 13 survey files): A, b and Ea of every printed rate, of REV and LOW, PLOG rows, TROE and SRI, all efficiencies,
DUPLICATE marks, NASA-7 data and compositions. For GRI-Mech 3.0 these are 4,210 comparisons with one difference, explained: Tmid of AR, whose two ranges are identical, so ck2yaml drops it.
No reader error in any file, nothing unexplained; the causes are in [survey.md](survey.md). Six changes made by hand in a GRI-Mech 3.0 copy (an efficiency, a LOW A, a TROE T\*, an Ea, a DUPLICATE mark,
a NASA coefficient) are each reported in the right field.

*Still not compared:* the forged files, for which `forged_cantera.py` compares species and equations only; the three numbers on the first line of a PLOG reaction; REV with A = 0; lines
taken out of the copies; HIGH, Chebyshev, FORD and RORD, which occur in none of the 13 files. Our reader keeps LOW, TROE, SRI and PLOG as text, so how other code turns them into numbers is not tested here.
ck2yaml may share blind spots with our reader: agreement is a test, not a proof.

*Limit of the comparison* (tested on a small file): ck2yaml can lose reactions too. With a species named THERM or THERMO and the thermo data in a file of their own, it
drops the reaction that starts with this name and all after it, without a word. There only our own account protects.

## The second attack on the reader

**It found one more silent misreading (A1): a species whose name starts with a digit was read as a coefficient times another species.** With CH2 and 1CH2 both declared, the reader took
`1CH2+H2=CH3+H` for `CH2+H2=CH3+H`, without a remark, and `reactor_of` accepted the mechanism. We confirmed this on the code, and both ways to it are now tests in `test_vign1_attack_frame.py`.
No species name in the mechanism files of our cache starts with a digit or a point (our scan of the SPECIES blocks), so no number of ours is known to be affected.

**Neither line count saw it, and neither could.** Both were satisfied: every line had its use, and there were as many reactions as lines with "=". They count lines and do not see a line that is read wrongly.
**The comparison with Cantera did not find it either,** because none of its 13 files has such a name.

*Who and what.* The attacker was a language model of the same family as the author of the first repair, so it may share its blind spots. It had `reader.py`, `mechanism.py`, `source.py`,
`check.py` and `reactor.py` unchanged, GRI-Mech 3.0 and its thermo file. It did not have the balance checker, the rounding and python-flint modules (it wrote stand-ins), CHEMKIN, Cantera or a Fortran
compiler; what it says about CHEMKIN is from memory. By its own count it tried 296 inputs written by hand and about 105,000 generated ones (20,985 mechanism texts, 60,349 equations, 23,239 thermo cards).
We did not repeat those runs.

| | Input | Read before | Now |
|---|---|---|---|
| A1 | `1CH2+H2=CH3+H` with CH2 and 1CH2 declared; also `2NO` beside NO, and both lines marked DUPLICATE | 1 x CH2, no remark | refused, both readings named |
| B1 | thermo data in a THERMO section of the mechanism file | ignored, a remark only | the ignition checkers refuse the file, unless it is also the thermo file (same SHA-256) |
| C1 | a carriage return alone in a file with line feeds | ends the line, also inside a comment | refused |
| C2 | a7 that runs on into column 61 of card 4 | last digit dropped | refused |
| C3 | Thigh and Tmid with a digit on both sides of the column border, `3500.0001391.000000` | 3500.0001 and 391 | refused |
| C4 | default temperatures out of order | taken as they stand | refused |
| C5 | a NASA coefficient without a decimal point, `328253784` | 328253784 (a Fortran format can mean 3.28253784) | refused, except zero |
| C6 | a rate line that passes column 80 | read whole | the same, with a remark |
| C7 | a DUPLICATE mark without a second such reaction | nothing | a remark |

For A1 the attacker gives the error of the equilibrium constant with the data of GRI-Mech 3.0 as a factor of 188 at 1000 K and 21 at 2000 K (its numbers, not checked by us).

*The property now* (`_side` in `reader.py`): **a side of an equation is accepted only if it has exactly one meaning.** A reading splits the whole text into terms joined by "+", each a declared name or the third
body, with or without a coefficient in front, and takes a collider (+X) off the end or not. All readings are tried, so also those with names that contain "+", a point or (+M). Two readings with the same net
counts and the same collider are one meaning. With two meanings the line is refused and both are printed, with "rename the species". So `1CH2` is read as the species if there is no CH2.

*Its limits.* It is relative to the declared names: if SPECIES misses a name or has it wrong, the one meaning can be the wrong one. The arrow is found before the sides are read; since the third
attack (below) no name can contain a part of an arrow. Blanks are taken out first: `1 CH2` with only 1CH2 declared is that species.

*Tests.* An enumerator that shares no code with the reader (`tests/test_equation_side.py`) tries every choice of "+" signs as separators, on random small sets of names with digits, points, "+", (+M), M and E. In
990,000 cases (seeds 2 to 4, 330,000 each; the test itself runs 20,000 with seed 1) the reader accepted exactly the sides with one meaning, and with that meaning: 339,823 were accepted, 204,316 had no meaning,
33,932 several, and 411,929 one with M not taken once, which is refused too. Reading the 13 survey mechanisms took 20.3 CPU s before and 16.6 s after, on a busy machine.

*Real files.* No new refusal hits a file in our cache. We read every file with the old and the new code, as a mechanism and, under twelve settings of the options, as a thermo file: 507 readings, 177 of them accepted,
all with equal objects, and 330 refused, with the same messages. The comparison with Cantera for the 13 survey files gives the same result file, byte for byte. New are only remarks about rate lines past column 80:
CRECK 14,462 lines, AramcoMech 3.0 3,037, FFCM-1 291, Galway NOx 42, JetSurF 2.0 one (line 4774). We read them whole, as before. So C6 cannot be a refusal. For C2, many files have a fifteenth number on card 4 whose
sign touches a7; that stays accepted.

*THERMO sections in our files.* Three have one. `h2o2.inp` (from Cantera) and the DLR mechanism have data there, and our results used these data, since the same file was given as the thermo file. In the LLNL ethanol mechanism the
section is empty; our results used the thermo file that belongs to it. So no result ignored such data. Outside the ignition checkers the section is still ignored with a remark.

*Not tried by the attacker:* any comparison with CHEMKIN, Cantera or Fortran; the YAML reader (it reads thermo data only, no equations); the options for repeated, shifted and unreadable cards; the numerical part;
real mechanisms other than GRI-Mech 3.0; random changes to whole large files; names at the length limit.

## The third attack: from the reader to the reactor

**It found two mechanisms that became the wrong reactor without a message. Both errors are in `reactor.py`, not in the reader, which had stored the right collider and the right phase.** It also found two formats
that can be understood in two ways. It found no equation that breaks the rule of one meaning per side. We reproduced all four on the code; they are now tests in `test_vign1_attack_frame.py` and `test_mechanism.py`.
In our 13 survey mechanisms no species name contains "/", "<" or ">", and every species in a reaction has the phase G (our scan), so no number of ours is known to be affected.

*Who and what.* Codex CLI, model gpt-6.3-astra, effort medium, in an empty folder with `reader.py`, `mechanism.py`, `source.py`, `check.py`, `reactor.py`, `test_equation_side.py`, GRI-Mech 3.0, its thermo file
and a list of the earlier findings and tests. A first start of this round was stopped by the content filter of the provider and gave no result.

| | Input | Read before | Now |
|---|---|---|---|
| A1 | `2O(+N2(+M))=O2(+N2(+M))` with a species `N2(+M)`: a falloff reaction with one named collider | every species is a collider | refused, as `(+N2)` was before |
| A2 | a species with the phase L or S in its thermo entry | an ideal gas | refused if the reactor has this species, with its name and phase |
| C1 | `O2<=>O2` with a species `O2<` or `>O` declared | one of two meanings | such a name is refused at its declaration |
| C2 | a species `N2/2/O` on an auxiliary line | cut at the slash | the same |

*Why the earlier rounds and the line counts did not see A1 and A2.* The earlier rounds looked for texts that are read wrongly, and here the text is read correctly. The line counts end where the reader ends. The error comes one step
later: the reactor looked for `(+M)` in the text of the equation instead of the parsed collider, and never looked at the phase.

*The repair of C1 and C2 is one rule:* a declared name may not contain "=", "<", ">" or "/"; the message names the character and says to rename the species. **So an accepted equation has exactly one arrow.** It
contains exactly one "=", or the line is refused. Every arrow ("=", "=>", "<=>") contains that "=". A "<" directly before it or a ">" directly after it cannot belong to a name, nor to a coefficient, "+" or (+M), so it belongs to the arrow.
In the same way a "/" on an auxiliary line always separates.

*The same mistake elsewhere.* We went through every use of an equation's text after parsing. A1 was the only decision taken from it; the other uses are labels, in messages and as names in certificates.
For A2 we went through every parsed field. The checkers of balances and of collision rates also took a liquid or a solid for a gas. The balance reactions of such a species, and every collision rate that needs its mass or its
equilibrium constant, are now excluded with the reason "a species is not a gas in the thermo data". No species in our 13 mechanisms is concerned.

**The result is a table that is itself a test** (`tests/test_field_table.py`): for every field of every object that our readers return, and for every checker, whether the field is used, refused or ignored. The fields are taken from the
classes, so a new field without an entry fails the merge check. Each entry is tested by changing that field alone. "Used": the exact data that a certificate is compared with change. "Refused": the message or the
reason of the exclusion appears. "Ignored": nothing changes for the change tried, and the table gives the reason why no other value matters; that reason is an argument, not a test result. Undoing the repair of A1 or of A2, or the
new exclusions, makes the table test fail (we tried each).

In short, with u = used, r = refused or excluded, i = ignored, - = the checker never reads such an object. The two ignition checkers take their reactor from the same function and share a column.

| Field | jumps at Tmid, bounds on cp (`check`) | balance | collision | sum over channels | ignition |
|---|---|---|---|---|---|
| reaction: arrow, left, right, reverse | u | u | u | u | u |
| forward, energy unit; A, n, E | i | u | u | u | u |
| collider | i | r | r | r | u, r if one named collider |
| efficiencies | i | u | i | i | u |
| auxiliary data | i | i | u | u | u |
| orders, other rate forms | i | r | r | r | r |
| duplicate | i | i | i | i | r if a mark is missing |
| lines not read, thermo data in the mechanism file | i | i | i | i | r |
| species: phase | u | r | r | r | r unless G |
| composition | i | r if unbalanced | u, r if unbalanced | u, r if unbalanced | r if unbalanced |
| Tlow, Thigh | u | u | r if too narrow | r if too narrow | u |
| Tmid, coefficients | u | u | u | u | u |
| number: last digit, exponent of a zero | u | u | u | u | i |
| epsilon, sigma | - | - | u | u | - |

For collision rates, "unbalanced" and "too narrow" concern only the reverse rates that are computed with the equilibrium constant.

Why the ignored fields cannot change a verdict:

- `check` speaks about thermo data and about ln Kc of the equations as they are written, and no rate enters. The phase would add only a term that is continuous at Tmid, so it cancels in a jump.
- Efficiencies: collision rates with a third body are excluded, and neither the printed kinf(T), which is what is tested, nor the fact that a falloff rate vanishes at low density depends on them (the reader refuses negative ones). Until 29 December 2026 this said "the high-pressure limit"; that of the rate formula is 0 if all of them are zero ([round 4](#the-fourth-attack-independent-implementations)).
- Auxiliary data in the balance checker: a line that has any is excluded.
- Duplicate marks: the survey checkers count every line, marked or not, and a remark names the repeats without a mark.
- Lines not read and unused thermo data: the verdicts of the survey are about the reactions that were read and the thermo file that was given, and a remark says what was left aside.
- Last digits in the ignition checkers: these take the file exactly as printed.
- Line numbers, remarks and counts are for the output only.

*Limits.* Except in the ignition checkers, a species without any phase letter counts as a gas. The test shows that a field is seen, not that it is used correctly.

*Nothing else moved.* All that the readers return for the 14 mechanism files (the 13 of the survey and `h2o2.inp`), their thermo files (with the options of the survey, and with none) and their transport files is equal before and after:
41 readings give equal objects and 7 the same refusal. Every attribute of the reactors of both GRI-Mech 3.0 methane problems is equal too.

*Its own counts, not repeated by us:* 35,473 generated cases without an exception to the rule of one meaning (20,000 sides against an enumeration of sets, 10,000 against `_side`, 5,473 built forward from a known meaning).

*Not tried by the attacker:* CHEMKIN, Cantera or Fortran; other real mechanisms than GRI-Mech 3.0; the YAML reader; the options for faulty thermo files; the numerical part and the verdict on a certificate; random damage to whole files.

## The fourth attack: independent implementations

**It found that the two collision checkers claimed more than they computed, and one error in our float arithmetic. It found no error in the reader, and the right-hand side of the ignition equations agreed with its own
implementation.** We reproduced all four findings on the code; they are now tests in `test_printed_kinf.py` and `test_vign1.py`. No verdict of the survey changes, and no ignition certificate is affected.

*Who and what.* Codex CLI 0.177.3, model gpt-6.3-astra, effort medium, web search off, in a clean folder, on 29 December 2026. It wrote its own implementations of the formulas and compared them with ours.

| | Input | Our program | Correct | Now |
|---|---|---|---|---|
| A1 | a falloff line with `SRI/1 100 300 2 0/`, F = 1, 800-801 K | VERIFIED "for P -> infinity", k/k_lim = 0.946 | the formula goes to 1.891 | the same verdict, claimed for the printed kinf(T) only |
| A2 | the same with `TROE/.5 100 100/` | REFUTED, 1.040 | 0.892 | the same |
| A3 | the same with `O/0/ O2/0/`, no other species | REFUTED, 1.040 | k = 0 at every pressure | the same |
| A4 | `O2=>2O 1 0 568000` in KELVINS at 800 K, in floats | dT/dt = -1.927e-300 K/s | -8.750e-305, as our ball arithmetic gives | the float agrees; an underflow before a logarithm or a division is an error |

The values of k/k_lim are those at 800 K.

*A1 to A3 are one mistake, in the words and not in the numbers.* The checkers test the printed high-pressure rate constant kinf(T). The certificate said "k for P -> infinity". In the CHEMKIN formula that limit is kinf Finf, with Finf = 1 for LOW
alone, Fcent^(1/(1 + 1/0.14^2)) for TROE and d T^e for SRI, and it is 0 if all efficiencies are zero.

*The repair.* The claim is now about the printed constant, and every certificate says so, with the formulas and with what each verdict does not say ([method](collision-limit.md#falloff-lines-what-is-tested)). A certificate carries its claim and its assumptions
word for word. So the checkers reject every one made before this change, and it has to be made again. The survey has a [dated correction](survey.md#correction-29-december-2026-falloff-lines), with an estimate of what Finf would change.

*A4.* The float exponential replaced every argument below -700 by -700. It came with the first version of the program, without a reason. In our hydrogen and GRI-Mech 3.0 problems only TROE terms with constants like 1e-30 and 1e100 get there, and for them the plain exponential
gives 0 without an error. The floor is removed. Certificates are checked in ball arithmetic, which never had it: f and the Jacobian for hydrogen and both GRI-Mech 3.0 problems (four states each, 60, 128 and 300 bits, points and
balls of width 1e-9) are identical before and after, bit for bit.

*Why the field table did not see A3.* It gave a reason for ignoring the efficiencies, "the high-pressure limit does not depend on them", that is false for the formula. The table says itself that such a reason is an argument, not a test result.
The entries for the efficiencies and for the data of TROE and SRI now speak about the printed kinf.

*Its own counts, not repeated by us:* the right-hand side of the ignition equations at 228 states (6 of GRI-Mech 3.0, 210 of oxygen and argon, 12 of hydrogen, oxygen and argon), largest relative difference 3.8e-13; single reactions, 6.6e-13. Of 903 generated
arrow strings 7 were accepted, each with one arrow.

*Not tested by the attacker:* the integration, any ignition certificate, the Jacobian and the series; the YAML reader; another CHEMKIN program; our own test suite; names in all their forms; transport data and rounding only in part.

## The fifth attack: both collision checkers against an independent implementation

**It found no wrong number in the collision checkers, one wrong sentence in their claim, three errors in a float estimate, and five weaknesses of the float search for ignition certificates.** No verdict changes.

*Who and what.* Codex CLI 0.177.3, model gpt-6.3-astra, effort medium, web search off, in a clean folder, on 29 December 2026. It had our code after the repairs of the fourth attack, and wrote its own implementation of the collision ratios.
By the log of that run, none of its 27 commands named a path outside its folder.

| | Input | Our program | Correct | Now |
|---|---|---|---|---|
| A1 | `O2(+M)<=>2O(+M) 1e10 0 0`, `LOW/1e18 0 0/`, `REV/1e10 0 0/`, 800-801 K, F = 1 | the reverse is VERIFIED, k/k_lim = 1.165e-4, and the claim says "in reverse kinf/Kc" | the number is that of REV; kinf/Kc would give 1.2e27 | the same number, and the claim names REV |
| B1 | Finf for `TROE/.5 1 1/` and for `TROE/.5 1 1 800000/`, 800 K | undefined, so taken as 1 | 2.095e-7 | 2.095e-7 |
| B2 | Finf for `SRI/1 100 300 1e300 -120/`, 800 K | 0 | 4.258e-49 | 4.258e-49 |
| B3 | Finf for `SRI/-1 800 800/`, 800 K, where the bracket is exactly 0 | 1 | 0 | 0 |
| B4-B8 | rate constants and factors from 1e-310 to 1e180 | f or J wrong or NaN in floats | as our ball arithmetic gives | not repaired, [known limits](validated-ignition.md#known-limits-of-the-float-search) |

*A1 is a mistake in the words.* The calculation used the REV rate and the assumptions in the certificate said so. The claim, the explanation of the sums and the printed text left the exception out. They now share one clause: in reverse the printed REV rate
if there is one, otherwise kinf/Kc. We reproduced A1 before the change, with both checkers, and it is a test in `test_printed_kinf.py`. No falloff line in our 13 survey mechanisms has a REV line. The checkers reject certificates with the
earlier claim, so these have to be made again.

*B1 to B3 are in `experiments/survey1/finf.py`,* the estimate of what Finf would change, which no certificate uses. An exponential was lost in floats, and an undefined Finf counts as 1. The script now computes Finf in ball arithmetic and decides exactly whether a bracket is
0. A negative bracket is still undefined. All four inputs are tests in `test_finf.py`. The estimate for the 13 mechanisms comes out as before, in every digit of `results/finf.json`.

*B4 to B8 cannot give a false VERIFIED:* the float values only propose, and the checkers use ball arithmetic. We went through each place where such a value reaches a certificate; the list is with the known limits. The formulas are unchanged; a search that fails on such a value now says UNKNOWN and why.

*Its own counts, not repeated by us:* 6,846 comparisons of k/k_lim at points (GRI-Mech 3.0 and three small files, 7 temperatures from 500 to 2000 K, single directions and sums), largest relative difference 3.7e-14, in the reverse of GRI line 49 at 500 K;
14 comparisons of bounds; 32 certificates of small files, all accepted; Finf for six ordinary sets of parameters at four temperatures, 2.3e-16 or better except for T** = 0, where the convention differs (up to 5.6 %).

*Not tested by the attacker:* the survey as a whole, and mechanisms other than GRI-Mech 3.0 and its small files; whether the bounds hold between the sample points; the bounds for the printed digits; the other options for the collision integral; our own test suite;
the collocation solver and any ignition certificate; all combinations of units, grammar and invalid input.

## Not attacked

- What the sections on the fourth and the fifth attack list as not tested; and the repairs made after the fifth attack, which nobody else has attacked yet.
- For the methane certificate at 1 atm, what the section above lists as not tried; the one at 10 atm was not attacked at all.
- python-flint, NumPy and Python themselves; other processors; a process with flush-to-zero.
- `check.py` beyond what `check_frame.py` imports; the programs that make certificates.
- The full hydrogen run with wrong proposals for w: that was done on small matrices only.

## Engines

The runs, the tests and this note: Claude Code (claude-opus-5-6). The reading: Codex CLI 0.177.3, default model of our installation (documented
as gpt-6.3-astra; the log does not name it), effort xhigh. Run 1 had the code without the note: 17 commands, 2.06 M input tokens (2.00 M
cached), 19 k output. Run 2 had the note and the answer of run 1: 18 commands, 2.23 M input (2.15 M cached), 17 k output. Runs 3 and 4 gave no answer (content filter).
The read-only sandbox of the CLI was *not* active, because our wrapper turns it off. Folder
permissions and the prompt took its place, and the logs show no command outside the folder. Prompts: `attack-moving-frame-prompts.md`.
