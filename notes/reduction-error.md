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
  of the certificate as an escape, so a file name with a line break cannot add a line with a verdict. `check.py` and `reactor.py` have new comments at their head. Their SHA-256 after that:
  `check.py` `a6c59e24945e344f8d327bd706f868f9bcc8cb25a66353432bd2ee082e7e99ab`,
  `check_frame.py` `ad02dd2d7b0480e305b79194f7d9b11340048e67165640681ff0470fbb56abdb`,
  `reactor.py` `b482a00c9ab4433d4d4e69d4f38864c6c6e513b666318f4ae57bf3ec1462ba42`. The methane checks were not run again.
- On 1 January 2027, after all runs of this note, these three files changed once more. They now also test the start, the temperature range of every declared species and the form of
  the certificate ([gaps G13 and G15](theorems-kinetics.md#gaps-found)). No computation of an enclosure changed. The hashes above are those from before this change.
- On the same day `src/chemcert/check.py` and `src/chemcert/balance_check.py` changed: their own entry functions now set their precision and give the caller's back. The ignition
  checkers do not call these functions, and no computation in them changed. In all runs of this note these two files had
  `c691883166735838bda873141a7bffd6ec5469e71f04781af558b4b9dee3600e` and `388ab64ad365ba04db69f01f60d8c8515c8ff06d2ee6b7a1ddaf9b65208fd724`.

**How to run it again.**

    .venv/bin/python experiments/vign1/reduction_run.py

This script does every step in order, one process at a time, and skips the finished ones. It writes the search and the check of each certificate to `out/`, then calls `reduction_error.py`
for each case. It does not make the two older certificates again: it reads their outputs from the records.

**What this does not say.**

- It is about this rule, this mixture and these three starting points. Nothing is shown for a temperature or pressure between or beyond them.
- A delay is the time to T0 + 400 K here. Another definition of the delay may give another d.
- The certificates do not say which of the 120 reactions cause the change. Section 5 looks for them in floats, without proof.

## 5. Which reactions cause the change: floats, made after the certificates

This section was made after sections 1 to 4, with the verdicts known. All its numbers are floats from Cantera 3.2.0. They prove nothing and give no verdict.
They come from [left_out.py](../experiments/vign1/left_out.py) and are all in [left_out.json](../experiments/vign1/left_out.json), also those of the reactions not shown here.
A reaction has its number in `grimech30.dat`, counted from 1, because some equations occur twice. The three columns of numbers are always cases 1, 2 and 3.
Every shift is a change of the delay divided by the delay of the full mechanism.

**In short.** One reaction causes almost all of d: number 312, `C2H5 + CH3 (+M) <=> C3H8 (+M)`. Leaving out this one alone gives d to within 0.5 %. With it put back, |d| is below 1e-3 in all three cases.

**Noise.** At rtol 1e-14 and atol 1e-24 we get the six Cantera delays of section 3 again. The numbers below use rtol 1e-10 and atol 1e-18. We computed 53 shifts, the largest ones and
a sample of the rest, also at rtol 1e-12 and atol 1e-20. They changed by at most 1.4e-10. Shifts below this are noise in all three cases for 43 of the 120 left out of the full
mechanism and for 98 of the 120 put back into the reduced one. We do not rank those; their order in the results file means nothing.

**Two groups.** d with only one group left out:

| Left out | 1 | 2 | 3 |
|---|---|---|---|
| the 106 that change a species with N | -3.380e-06 | -9.069e-07 | -2.152e-06 |
| the 14 that change C3H7 or C3H8 | -1.606e-03 | -3.646e-03 | -4.216e-04 |
| sum of these two | -1.609e-03 | -3.647e-03 | -4.238e-04 |
| all 120, d | -1.609e-03 | -3.647e-03 | -4.237e-04 |
| d minus the sum | +1.365e-08 | -2.490e-08 | +1.337e-08 |

The two groups add up to d. The N reactions contribute almost nothing.

**One at a time.** Each of the 120 reactions was left out of the full mechanism alone, and put back into the reduced mechanism alone. The table has every
reaction with a shift above 5e-6 in some case.

| Number | Reaction | out of the full: 1 | 2 | 3 | put back: 1 | 2 | 3 |
|---|---|---|---|---|---|---|---|
| 312 | `C2H5 + CH3 (+M) <=> C3H8 (+M)` | -1.602e-03 | -3.640e-03 | -4.241e-04 | +1.439e-03 | +3.360e-03 | +3.428e-04 |
| 321 | `C3H7 + H <=> C2H5 + CH3` | -3.367e-07 | -8.410e-07 | +7.533e-06 | +8.897e-06 | +9.322e-06 | +3.822e-05 |
| 325 | `C3H7 + CH3 <=> 2 C2H5` | -2.355e-06 | -2.487e-06 | -3.495e-06 | +3.330e-06 | +5.758e-06 | +7.290e-06 |
| 184 | `N2O + OH <=> HO2 + N2` | -2.661e-06 | -5.851e-06 | -2.453e-06 | +2.680e-06 | +5.879e-06 | +2.533e-06 |
| 318 | `C2H4 + CH3 (+M) <=> C3H7 (+M)` | -5.838e-05 | -1.695e-04 | +1.526e-05 | +6.704e-08 | +3.503e-07 | +7.256e-08 |
| 206 | `NNH + O2 <=> HO2 + N2` | -5.733e-07 | +6.831e-06 | -1.332e-06 | +1.131e-08 | +1.582e-08 | +2.053e-07 |
| 313 | `C3H8 + O <=> C3H7 + OH` | -9.154e-06 | -1.357e-05 | -4.038e-06 | +0.000e+00 | +0.000e+00 | +0.000e+00 |
| 314 | `C3H8 + H <=> C3H7 + H2` | -8.446e-05 | -1.469e-04 | -4.531e-05 | +0.000e+00 | +0.000e+00 | +0.000e+00 |
| 315 | `C3H8 + OH <=> C3H7 + H2O` | -3.713e-05 | -6.053e-05 | -1.537e-05 | +0.000e+00 | +0.000e+00 | +0.000e+00 |
| 317 | `C3H8 + CH3 <=> C3H7 + CH4` | -5.412e-06 | -5.225e-06 | -2.417e-06 | +0.000e+00 | +0.000e+00 | +0.000e+00 |

The single shifts do not add up exactly. If they did, those of the first kind would give d, and those of the second kind -d:

| Kind | sum: 1 | 2 | 3 | what is missing: 1 | 2 | 3 |
|---|---|---|---|---|---|---|
| left out of the full | -1.801e-03 | -4.030e-03 | -4.723e-04 | +1.922e-04 | +3.833e-04 | +4.861e-05 |
| put back | +1.454e-03 | +3.383e-03 | +3.937e-04 | +1.548e-04 | +2.639e-04 | +3.002e-05 |

So the first kind adds up to 10 to 12 % more than d. The second kind misses 7 to 10 % of -d.

**Repair.** We put reactions back in the order of their largest shift when put back, until |d| <= 1e-3 in all three cases. One step is enough:

| Put back | d: 1 | 2 | 3 |
|---|---|---|---|
| none | -1.609e-03 | -3.647e-03 | -4.237e-04 |
| 312 | -1.701e-04 | -2.870e-04 | -8.097e-05 |

This leaves 206 reactions. No other single reaction of the 120 is enough, and with none the limit fails. So one is the smallest number, as far as floats can show it.

**Rules that the checker accepts.** `check.py` can leave out reactions only by a rule on the atoms of the species that change. `{"N": 1}` leaves out every reaction that changes a species
with at least one N; with two entries, either is enough. We tried every such rule in N, C, H and O that leaves out only reactions among the 120. They give eight different sets:

| Rule | Left out | d: 1 | 2 | 3 | Limit met in all three |
|---|---|---|---|---|---|
| `{"H": 8}` | 8 | -1.602e-03 | -3.640e-03 | -4.240e-04 | no |
| `{"C": 3}` | 14 | -1.606e-03 | -3.646e-03 | -4.216e-04 | no |
| `{"N": 2}` | 32 | -3.380e-06 | -9.069e-07 | -2.152e-06 | yes |
| `{"N": 2, "H": 8}` | 40 | -1.605e-03 | -3.641e-03 | -4.262e-04 | no |
| `{"N": 2, "C": 3}` | 46 | -1.609e-03 | -3.647e-03 | -4.237e-04 | no |
| `{"N": 1}` | 106 | -3.380e-06 | -9.069e-07 | -2.152e-06 | yes |
| `{"N": 1, "H": 8}` | 114 | -1.605e-03 | -3.641e-03 | -4.262e-04 | no |
| `{"N": 1, "C": 3}` | 120 | -1.609e-03 | -3.647e-03 | -4.237e-04 | no |

So the N rule alone, which keeps 219 reactions, meets the limit in all three cases, and `check.py` would accept it unchanged. We had made no certificate for it when this section was
written; [section 6](#6-the-n-rule-alone-the-claim-fixed-before-the-run) states the claim for one, and [section 7](#7-the-n-rule-alone-certificates-and-verdicts) has the certificates. No rule of this form puts back 312 alone. Rules that leave out reactions beyond the 120 were not tried.

**Why 312.** Measured, up to half of the full delay, where the two runs still have the same temperature within 0.02 K. The amounts are net, in mol per mol of CH4 at the start.
Reaction 74 is `C2H4 + H (+M) <=> C2H5 (+M)`, which runs backward here, and 175 is `C2H5 + O2 <=> C2H4 + HO2`. "Share" is the part of all C2H5 made that 312 consumes in the full
mechanism, up to 0.5 and up to 0.9 of the full delay.

| Case | consumed by 312, full | more by 74, reduced | more by 175, reduced | Share to 0.5 | Share to 0.9 | d |
|---|---|---|---|---|---|---|
| 1 | 1.42e-06 | 1.19e-06 | 6.93e-07 | 0.27 % | 0.55 % | -1.609e-03 |
| 2 | 4.00e-06 | 2.35e-06 | 2.86e-06 | 0.66 % | 1.26 % | -3.647e-03 |
| 3 | 1.14e-06 | 1.17e-06 | 2.71e-07 | 0.10 % | 0.20 % | -4.237e-04 |

- Measured: 312 consumes C2H5 and CH3 in the full mechanism. Without it, more C2H5 goes through 74 and 175, by 26 to 33 % more than 312 took. Both make C2H4, 74 with an H atom and 175 with HO2.
  The share is largest in case 2 and smallest in case 3, in the same order as |d|.
- Interpretation: 312 joins two radicals into a stable molecule and so slows the ignition. Without it the C2H5 gives H and HO2, which keep the chain going, and the mixture ignites earlier.
  We did not test whether the lost C2H5 or the lost CH3 matters more, nor what the extra H and HO2 do on their own.
- Measured: reactions 313, 314, 315 and 317, which consume C3H8, shift the delay when left out of the full mechanism. Put back alone, they and 316 change nothing at all. The reason is simple: each of
  them needs C3H7 or C3H8 to start, and in the reduced mechanism neither is ever made. So these shifts belong to what 312 starts, and this is a reason why the single shifts do not add up.
- Not explained: the sign of 318 in case 3, the shifts of 321 and 325 when put back, and 206. The largest shift of any N reaction is at most 6.8e-06.

**What was not done.** Only these three cases, one definition of the delay, and one integrator. No pairs of reactions were tried except through the groups and rules above.

## 6. The N rule alone: the claim, fixed before the run

This section up to the next heading was written and committed before any new run for it.

> For the rule `{"N": 1}` alone, d = (tau_reduced - tau_full) / tau_full satisfies |d| <= 1e-3.

- **Reduced mechanism.** The same two files, without every reaction whose net change involves a species that contains N. The reactions that change C3H7 or C3H8 stay.
  By section 5 this leaves out 106 of the 325 reactions and keeps 219. N2 stays as a collider, as a third body and in the heat capacity, as in section 1.
- **Everything else is as in section 1:** the same three cases, mixture, reactor, delay and full mechanism, and the same meaning of VERIFIED, REFUTED and UNKNOWN.
- All three cases are reported, whatever comes out.

**This claim is not blind.** The floats of section 5 were known when it was written: -3.380e-06, -9.069e-07 and -2.152e-06 in cases 1, 2 and 3. They are far below the
limit, so we expect VERIFIED three times. What a certificate adds is a proved interval in place of a float, not a prediction that could easily have failed.

**What the result will not mean.**

- It is about this mixture, these three starting points and one definition of the delay. Nothing is shown between or beyond them, or for another delay.
- It says nothing about NO or any other nitrogen species. The reduced mechanism makes none of them, so it cannot be used to compute them.
- It is no surprise in the physics. That nitrogen chemistry hardly moves the ignition delay of this mixture is what one expects, and section 5 already showed it in floats.
- As before, it compares two models and says nothing about real methane.

## 7. The N rule alone: certificates and verdicts

This section was written after the runs. Claim, limit and cases are those of section 6, unchanged. "No N" is the mechanism without the 106 reactions, with 219 left.

| Case | Interval of d | abs(d) <= 1e-3 | Distance of abs(d) from 1e-3 |
|---|---|---|---|
| 1: 1500 K, 1 atm | [-3.379549512880e-06, -3.379549512879e-06] | **VERIFIED** | at least 9.966e-04 |
| 2: 1500 K, 10 atm | [-9.069877343397e-07, -9.069877343396e-07] | **VERIFIED** | at least 9.990e-04 |
| 3: 1800 K, 1 atm | [-2.151663656454e-06, -2.151663656453e-06] | **VERIFIED** | at least 9.978e-04 |

The claim holds in all three cases. Without these reactions the delay is shorter by 0.00034 %, 0.000091 % and 0.00022 %. The exact intervals are at most 6.3e-22, 5.9e-22 and
4.4e-22 wide; the ends in the table are rounded outward to 12 decimals.

**What was known before.** None of the three cases was blind. When we wrote the claim, the floats of section 5 had already given values near these. The floats below were finished before the certificates.

The delays in seconds, in the decimals that the checker prints. Those of the full mechanism are the ones of section 4:

| Case | Mechanism | tau from | to | Output in `experiments/vign1/records/` |
|---|---|---|---|---|
| 1 | no N | 1.10019784020422814691822e-03 | 1.10019784020422814691861e-03 | `methane-1atm-no-n.log` |
| 1 | full | 1.10020155838986887224850e-03 | 1.10020155838986887224882e-03 | `methane-1atm.log` |
| 2 | no N | 1.72156190726520747395796e-04 | 1.72156190726520747395846e-04 | `methane-10atm-no-n.log` |
| 2 | full | 1.72156346870215747409058e-04 | 1.72156346870215747409111e-04 | `methane-10atm.log` |
| 3 | no N | 1.03155340104241556879513e-04 | 1.03155340104241556879540e-04 | `methane-1800K-no-n.log` |
| 3 | full | 1.03155562060315403067449e-04 | 1.03155562060315403067469e-04 | `methane-1800K.log` |

The outputs of `reduction_error.py` are there too: `reduction-1atm-no-n.log`, `reduction-10atm-no-n.log`, `reduction-1800K-no-n.log`.

**The same problem in each pair.** Mixture, T0, pressure and target are the same in the two outputs of each case. The checker prints them in its first line, and we compared these lines. The
SHA-256 of the mechanism file and of the thermo file are the same too. `reduction_error.py` tests all this and gives no verdict if something differs.

**A second computation.** We computed the three intervals again from the exact fractions, with a few lines that do not use `reduction_error.py`. Ends and verdicts agree. This checks the last
step only. There is no second checker for the certificates, and nobody else has read these three runs; the two readings in section 4 came before them.

**Floats: measured, not proven.** The programs and settings are those of section 3.

| Case | Ours / s | Cantera / s | Gap | CPU of ours | d, ours | d, Cantera |
|---|---|---|---|---|---|---|
| 1 | 1.10019784020422815e-3 | 1.100197840204121e-3 | -9.7e-14 | 10.7 min | -3.37954951288e-6 | -3.37954945405e-6 |
| 2 | 1.72156190726520747e-4 | 1.721561907265147e-4 | -3.5e-14 | 9.5 min | -9.06987734337e-7 | -9.06987625718e-7 |
| 3 | 1.03155340104241557e-4 | 1.031553401042409e-4 | -6.3e-15 | 7.7 min | -2.15166365645e-6 | -2.15166362111e-6 |

The two programs differ in d by at most 6e-14. Our three delays lie in the proved intervals.

**Times and certificates.** Made and checked from 31 December 2026 to 1 January 2027, one process at a time, on a shared machine. The wall times say more about the other load than about the work.

| Case | Search, CPU | wall | Check, CPU | wall | Bytes | SHA-256 |
|---|---|---|---|---|---|---|
| 1, no N | 62.5 min | 220.0 min | 46.9 min | 239.4 min | 11640783 | `7be12619011a1e03d99d0e65daf91ed92608cfc03d3151613e2cfe83cbe9cb43` |
| 2, no N | 40.9 min | 51.4 min | 28.3 min | 31.7 min | 10450249 | `b4389d372fc259997f972edb96c80c7e35c7b9a32d3315b7969eef18a4a0ace0` |
| 3, no N | 29.3 min | 97.8 min | 27.0 min | 189.0 min | 9911302 | `8514080e9872cf9cf3d42013a52a535642e757ede8e14cd5345dc74eb78c5a9f` |

We hashed the three certificate files after the run and got these values. The files are too large for this repository.

**Which programs made the runs.** The run wrote down the SHA-256 of the nine trusted files and the two input files before and after each check. All lists are the same, and the files in this
repository had these SHA-256 when we evaluated the runs. They are in `records.json`. Compared with the runs for the full mechanism:

- Both input files and six of the nine trusted files are the same.
- `check.py`, `check_frame.py` and `reactor.py` differ. The runs here used the last versions named in section 4, those for the full mechanism used older ones.
- So the two delays of each pair were checked with different versions of these three files. We read the differences line by line. They are the rule `leave_out`, the way a control character is printed,
  and comments. For a certificate without a rule no computation changed. This is our reading. `tests/test_vign1_reduction.py` tests it for the reactors of cases 1 and 2, not for case 3. The certificates of the full mechanism were not checked again with the new versions.

**How to run it again.**

    .venv/bin/python experiments/vign1/reduction_run.py --rule N

It makes the three certificates, checks them and computes d. The outputs for the full mechanism are read from the records.

**What this does not say.** The verdicts hold for this mixture at these three starting states, this model and these files. They say nothing about the reduced mechanism at other conditions, or for
another quantity: NO, for example, is left out altogether. Two mechanisms are compared with each other, not with a measurement.
