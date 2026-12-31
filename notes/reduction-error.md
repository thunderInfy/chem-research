# How far does a mechanism with fewer reactions move the ignition delay?

Leaving reactions out of a mechanism is usually judged by comparing two numerical runs. Here we bound the difference between the two
models themselves: both delays are enclosed by certificates, and the difference is computed from the two intervals in exact arithmetic.

This is a statement about two models. It says nothing about real methane. "Reduced" means here that reactions are left out by a simple
rule. The result is no published reduced mechanism, and nobody proposed it as a good one.

## 1. The claim, fixed before the run

Sections 1 and 2 were written and committed before any delay was computed for this note.

> d = (tau_reduced - tau_full) / tau_full satisfies |d| <= 1e-3.

We ask this in three cases:

| case | T0 | pressure |
|---|---|---|
| 1 | 1500 K | 1 atm = 101325 Pa |
| 2 | 1500 K | 10 atm = 1013250 Pa |
| 3 | 1800 K | 1 atm = 101325 Pa |

- **Mixture.** CH4 : O2 : N2 = 1 : 2 : 7.52 by moles. Every other species starts at exactly zero.
- **Reactor.** Adiabatic, constant volume, ideal gas, as in [ignition-model.md](ignition-model.md).
- **Delay tau.** The first time at which T = T0 + 400 K.
- **Full mechanism.** GRI-Mech 3.0 as this repository reads it: 53 species, 325 reactions.
- **Reduced mechanism.** The same two files, without every reaction whose net change involves a species that contains N or more than two C
  atoms. A species that stands on both sides with the same coefficient has no net change, so it is a mere collider and does not count.
- **Verdict.** VERIFIED if the whole interval of |d| is at most 1e-3. REFUTED if the whole interval is above 1e-3. UNKNOWN otherwise.
- All three cases are reported, whatever comes out.

**What the rule leaves out.** We listed the reactions before the run. 325 are read, 120 are left out, 205 stay. 106 of the 120 change a species
with N. The other 14 change C3H7 or C3H8, the only species with more than two C atoms. Two reactions with N2 stay, because N2 is only a
collider there: `H+O2+N2<=>HO2+N2` (line 62 of `grimech30.dat`) and `CH2(S)+N2<=>CH2+N2` (line 226). N2 also stays as a third body and in the heat capacity.

**What was known before.** The claim was not made blind for case 1. [validated-ignition.md](validated-ignition.md) already had the certified delay of the
full mechanism in cases 1 and 2, and an unproven delay of the reduced one in case 1, 1.09843e-3 s. This gives d of about -1.6e-3, so we
expect REFUTED there. For cases 2 and 3 we knew no delay of the reduced mechanism, and for case 3 none of the full one.

## 2. From two delays to d

Let tau_full lie in [a, b] and tau_reduced in [c, e], with 0 < a <= b and 0 < c <= e. The quotient tau_reduced / tau_full grows with its
numerator and falls with its denominator. So

    c/b - 1  <=  d  <=  e/a - 1.

The ends are rational numbers, and we compute them exactly. Decimals are printed rounded outward. The two delays are treated as
independent, which can only make the interval wider. |d| lies between the smallest and the largest absolute value on this interval; the smallest is 0 if the interval contains 0.

**What is assumed.**

- Everything that [validated-ignition.md](validated-ignition.md), section 1, assumes for one delay: the files with the stated SHA-256 read as printed, the
  constants, one range of the NASA polynomials for each species, and the trusted programs.
- That the six intervals belong to the problems named above. The checker prints for each certificate which files, which initial state and
  which rule it has checked.
- For the full mechanism in cases 1 and 2 we use the outputs that the checker printed for [validated-ignition.md](validated-ignition.md), and do not check those
  certificates again. They are `methane-1atm.log` and `methane-10atm.log` in [experiments/vign1/records/](../experiments/vign1/records/README.md).

The rate constants are taken as exact numbers in both models. Their real uncertainty is far larger than the widths here. It
does not enter d as defined, because both models use the same numbers. This does not mean that the uncertainty cancels in d.
Our d belongs to the rate constants as printed; with other rate constants it is another number.

## 3. Delays in floats: measured, not proven

All numbers of this section come from floating-point runs. They prove nothing and give no verdict. They were computed after sections 1 and 2 were committed.

"Ours" is `collocation.py`, degree 20, tolerance 1e-26. For the full mechanism in cases 1 and 2 it is a number inside the proved interval of
[validated-ignition.md](validated-ignition.md). "Gap" is the relative distance of Cantera 3.2.0 (rtol 1e-14, atol 1e-24) from ours.

| Case | Mechanism | Ours / s | Cantera / s | Gap | CPU of ours |
|---|---|---|---|---|---|
| 1: 1500 K, 1 atm | full | 1.10020155838986887e-3 | 1.100201558389697e-3 | -1.6e-13 | not run again |
| | reduced | 1.09843119412353264e-3 | 1.098431194123417e-3 | -1.1e-13 | 9.0 min |
| 2: 1500 K, 10 atm | full | 1.72156346870215747e-4 | 1.721563468701910e-4 | -1.4e-13 | not run again |
| | reduced | 1.71528501159300448e-4 | 1.715285011592833e-4 | -1.0e-13 | 8.9 min |
| 3: 1800 K, 1 atm | full | 1.03155562060315403e-4 | 1.031555620603111e-4 | -4.2e-14 | 11.9 min |
| | reduced | 1.03111850754629732e-4 | 1.031118507546303e-4 | +5.4e-15 | 7.2 min |

Ours and Cantera use the same reactions, but Cantera takes them from its own version of GRI-Mech 3.0. At looser tolerances Cantera is further away: up to 1.5e-11 at rtol 1e-12, up to 6.0e-9 at rtol 1e-9.
The quotients of these floats are

| Case | d, ours | d, Cantera | Expected verdict |
|---|---|---|---|
| 1 | -1.60912721204e-3 | -1.60912721199e-3 | REFUTED |
| 2 | -3.64695070690e-3 | -3.64695070685e-3 | REFUTED |
| 3 | -4.23741626846e-4 | -4.23741626799e-4 | VERIFIED |

In all three cases the mechanism with fewer reactions ignites a little earlier. The distance of |d| from the threshold is at least 5.7e-4, and the two programs differ in d by at most 5e-11.
So a certified interval for each delay with a relative width of 1e-4 would already decide every case.

## 4. Certificates and verdicts

All six delays have a checked certificate. For each case, `reduction_error.py` computed the interval of d from two outputs of `check_frame.py`.

| Case | Interval of d | abs(d) <= 1e-3 | Distance of abs(d) from 1e-3 |
|---|---|---|---|
| 1: 1500 K, 1 atm | [-1.609127212043e-03, -1.609127212042e-03] | **REFUTED** | at least 6.091e-04 |
| 2: 1500 K, 10 atm | [-3.646950706898e-03, -3.646950706897e-03] | **REFUTED** | at least 2.646e-03 |
| 3: 1800 K, 1 atm | [-4.237416268462e-04, -4.237416268461e-04] | **VERIFIED** | at least 5.762e-04 |

So the mechanism with fewer reactions ignites earlier in all three cases: by 0.16 %, 0.36 % and 0.042 %. The claim fails at 1500 K and holds at 1800 K and 1 atm. The
exact intervals are at most 6.4e-22, 5.4e-22 and 3.7e-22 wide; the ends in the table are rounded outward to 12 decimals.

**What was expected.** Case 1 was not blind: an earlier floating-point run gave d of about -1.6e-3 before the claim was written (section 1). In cases 2 and 3 the
claim came first. The floats of section 3 came before the certificates, and they agree with all three verdicts.

The delays in seconds, in the decimals that the checker prints:

| Case | Mechanism | tau from | to | Output in `experiments/vign1/records/` |
|---|---|---|---|---|
| 1 | reduced | 1.09843119412353263692494e-03 | 1.09843119412353263692534e-03 | `methane-1atm-reduced.log` |
| 1 | full | 1.10020155838986887224850e-03 | 1.10020155838986887224882e-03 | `methane-1atm.log` |
| 2 | reduced | 1.71528501159300448194057e-04 | 1.71528501159300448194099e-04 | `methane-10atm-reduced.log` |
| 2 | full | 1.72156346870215747409058e-04 | 1.72156346870215747409111e-04 | `methane-10atm.log` |
| 3 | reduced | 1.03111850754629731503108e-04 | 1.03111850754629731503128e-04 | `methane-1800K-reduced.log` |
| 3 | full | 1.03155562060315403067449e-04 | 1.03155562060315403067469e-04 | `methane-1800K.log` |

The exact fractions are in those outputs. The outputs of `reduction_error.py` are there too: `reduction-1atm.log`, `reduction-10atm.log`, `reduction-1800K.log`.

**A second computation.** We computed the three intervals of d again from the exact fractions, with a few lines that do not use `reduction_error.py`. The ends and the
verdicts agree. The first of the two readings below did the same with its own code. Both check the last step only. There is no second checker for the certificates themselves.

**Two readings.** Two language models read this work on 31 December 2026, each once and on its own. Neither found a wrong verdict.

- An OpenAI model (gpt-6.3-astra) read the argument of section 2 and found it correct. It computed the three d from the exact fractions before it opened our outputs of
  `reduction_error.py`; the ends and the verdicts agree. It had read this note, with the table above, before that. With its own parser it got the same 205 reactions.
- A Claude model (claude-opus-5-6) read how `reduction_error.py` handles its input, and ran it on many made-up pairs of outputs. It found no false verdict. It found that a crash
  had the exit code of UNKNOWN, and that eight wrong changes of the program passed our tests. Both are corrected. Only this model read the input handling.
- Neither reading covered the certificates, the reactor equations, or how `mechanism.py` builds the reaction orders and the stoichiometry. Only we have read the corrections.

**Times and certificates.** The four new certificates, made and checked on 31 December 2026, one process at a time, on a shared machine:

| Case | Search, CPU | wall | Check, CPU | wall | Bytes | SHA-256 |
|---|---|---|---|---|---|---|
| 1, reduced | 57.0 min | 111.9 min | 39.6 min | 55.7 min | 10601754 | `a40365f501d2cdb6cfa37211e8b99a0bc2810740e5185efdb40cf43504734865` |
| 2, reduced | 43.9 min | 54.0 min | 30.8 min | 36.5 min | 9317047 | `21e10c83ddcc9f9168c3dc1ec03672a97e46f5fdcb6a5ec97dc68b3a135a5702` |
| 3, reduced | 32.1 min | 43.6 min | 22.1 min | 48.5 min | 8903948 | `74495865ccb8f79958da1bcde1f67206bac748310af3d7a420eebb7ef6684009` |
| 3, full | 67.8 min | 152.9 min | 47.2 min | 60.6 min | 20733973 | `953c798ae4e4c4b42000fa760a451cdcd72daa573f52fcd49453b08f1f8437fe` |

The two older certificates, of the full mechanism in cases 1 and 2, are in the [README of the records](../experiments/vign1/records/README.md). The certificates are too large for this repository.

**Which programs made the runs.** The run wrote down the SHA-256 of the nine trusted files and of the two input files before and after each of the four checks. All eight lists are
the same. The files in this repository had the same SHA-256 when we evaluated the run.

- `check.py` had SHA-256 `e23211ca9228fddcdd569cbe7e7681ca2697aeea881774f4dceef338a1339534` in the four new runs.
- The two older runs used `check.py` from before it could leave reactions out, SHA-256 `942b050700df8f0c505c42c2eec04548312549c32e2aa9ac8be4aa4954336dba`. We compared the two
  versions line by line. The only difference is the rule `leave_out`. A certificate without this rule is checked as before.
- The other eight trusted files are the same in all six runs. The hashes are in `records.json`. Two of them are named here because they changed later:
  `check_frame.py` had `516c9f7334a7279e7d67109367f6fda89665e3a38d023676fc611f0a9749f5b1` and
  `reactor.py` had `51c253153ac925defa19c92b7a46e9ce3743c83112a793714cde0f464b630cac`.
- After the comparison we changed three of these files, but no computation in them. `check.py` and `check_frame.py` now print a control character in a file name or in a text
  of the certificate as an escape, so a file name with a line break cannot add a line with a verdict. `check.py` and `reactor.py` have new comments at their head. The new SHA-256:
  `check.py` `a6c59e24945e344f8d327bd706f868f9bcc8cb25a66353432bd2ee082e7e99ab`,
  `check_frame.py` `ad02dd2d7b0480e305b79194f7d9b11340048e67165640681ff0470fbb56abdb`,
  `reactor.py` `b482a00c9ab4433d4d4e69d4f38864c6c6e513b666318f4ae57bf3ec1462ba42`. The methane checks were not run again.

**How to run it again.**

    .venv/bin/python experiments/vign1/reduction_run.py

This script does every step in order, one process at a time, and skips the finished ones. It writes the search and the check of each certificate to `out/`, then calls `reduction_error.py`
for each case. It does not make the two older certificates again: it reads their outputs from the records.

**What this does not say.**

- It is about this rule, this mixture and these three starting points. Nothing is shown for a temperature or pressure between or beyond them.
- A delay is the time to T0 + 400 K here. Another definition of the delay may give another d.
- It does not say which of the 120 reactions cause the change.
