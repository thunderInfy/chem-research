# Does a checker depend on the precision its caller has set?

flint (`ctx.prec`, in bits) and decimal (`getcontext().prec`, in digits) keep one precision for the whole process. A checker that does not set its
own computes with whatever its caller has left there. Then its answer can change with the caller. That is a defect, whatever the answer is.

We ran one small certificate per checker. What follows holds for these certificates and these settings, and for nothing else. "Same" is no proof
that a checker never depends on its caller.

## What was run

    uv run python experiments/caller_precision/run.py FOLDER [CASE ...]

Each run is a new process that calls the function behind the command. The reference runs with the precisions that the import leaves. Then:

- **after**: import the checker, set the precisions, call it. This is the order that finds a checker that sets its precision only at import.
- **before**: set the precisions, import the checker, call it.
- **again**: as "after", then put the precisions back and call it a second time. This finds what the first call leaves behind, such as a cached number.

The settings are 53 bits with 28 digits, and 512 bits with 200 digits. A third one, 10 bits with 5 digits, is a probe: nobody works like that, but it
shows a dependence that 53 bits can hide. We compare the exit code and all printed text, and the log file if there is one, without times and memory.
A checker that needs more than 20 s for the reference ran only in the order "after" and only at the first two settings.

## The result

The rows of `check`, `balance_check`, `balance_count_check`, `collision_check`, `collision_total_check` and `count1/tree_check` show the version before
the repair. The three rows of `vign1` were measured again on 1 January 2027, after the ignition checkers had learned to test the start and the range of every
declared species, and after the repair of defects 1 and 2. Before, they had shown the same, except for the seconds.

| checker | reference, s | exit code | 53 bits, 28 digits | 512 bits, 200 digits | 10 bits, 5 digits | gives it back |
|---|---|---|---|---|---|---|
| chemcert.check | 0.1 | 0 | **after: exit 1** | same | **after: exit 1** | yes |
| chemcert.balance_check | 0.1 | 0 | same | same | **after: exit 1, again: exit 1** | yes |
| chemcert.balance_count_check | 0.1 | 0 | same | same | **after: exit 1, again: exit 1** | yes |
| chemcert.collision_check | 0.1 | 0 | same | same | **after: exit 1, again: exit 1** | yes |
| chemcert.collision_check, falloff | 0.1 | 0 | same | same | **after: exit 1, again: exit 1** | yes |
| chemcert.collision_total_check | 0.1 | 0 | same | same | **after: exit 1, again: exit 1** | yes |
| chemcert.collision_total_check, falloff | 0.2 | 0 | same | same | **after: exit 1, again: exit 1** | yes |
| chemcert.energy_claim | 0.3 | 0 | same | same | same | yes |
| chemcert.molecule_claim | 0.4 | 0 | same | same | same | yes |
| twoel.he_check | 0.3 | 0 | same | same | same | yes |
| twoel.h2plus_check | 0.7 | 0 | same | same | same | yes |
| twoel.h2_check | 89.0 | 0 | same (after only) | same (after only) | not run | yes |
| twoel.heh2plus_check | 7.7 | 0 | same | same | same | yes |
| twoel.h2_depth_check | 39.4 | 0 | same (after only) | same (after only) | not run | yes |
| twoel.hehp_check | 155.2 | 0 | same (after only) | same (after only) | not run | yes |
| count1/tree_check | 0.1 | 0 | same | same | **after: exit 1, again: exit 1** | yes |
| band1 | 6.0 | 0 | same | same | same | no, 128 bits |
| rhf1 | 0.2 | 0 | same | same | same | no, 192 bits |
| rhf1k | 0.2 | 0 | same | same | same | no, 256 bits |
| rhf3 | 10.5 | 0 | same | same | same | no, 128 bits |
| rhf3k | 185.1 | 0 | same (after only) | same (after only) | not run | no, 96 bits |
| rhfpsp/check | 15.0 | 0 | same | same | **after: other digits, before: other digits** | yes |
| rhfpsp/kpoint | 5.3 | 0 | same | same | same | no, 128 bits |
| rhfhcp/kpoint | 237.0 | 0 | same (after only) | no answer, stopped after 1500 s | not run | no, 128 bits, 120 digits |
| rhfnband | 86.0 | 1 | same (after only) | same (after only) | not run | no, 128 bits |
| explicit, fcc | 42.7 | 0 | same (after only) | same (after only) | not run | no, 128 bits |
| explicit, hcp | 95.8 | 0 | same (after only) | same (after only) | not run | no, 128 bits |
| fcclower | 251.8 | 1 | same (after only) | same (after only) | not run | no, 128 bits |
| gaproute, fcc without the gap | 54.8 | 0 | same | same (after only) | not run | no, 128 bits |
| gaproute, hcp without the gap | 42.2 | 0 | same (after only) | same (after only) | not run | no, 128 bits |
| vign1/check | 99.4 | 0 | same (after only) | same (after only) | not run | no, 160 bits |
| vign1/check_family | 32.1 | 0 | same (after only) | same (after only) | not run | no, 160 bits |
| vign1/check_frame | 127.1 | 0 | same (after only) | same (after only) | not run | no, 160 bits |

"Gives it back": whether the process has the caller's precision again after the call. Where it says no, the number is the precision left behind.
We saw no effect of that on a verdict, but the next program in the same process starts there.

Where the exit code differs, a good certificate was refused. We did not see a bad one accepted, and we did not look for one.

## The defects

**1. `chemcert.check` depended on its caller at 53 bits. Repaired.** It set 256 bits when it was imported and never again. Input: `thermo.json` made
from `tests/data/synthetic.inp`. The comparison in `check_enclosure` needs more than 53 bits: the ends are compared to 1e-20. The order is "after":

| set by the caller | before the repair | after it |
|---|---|---|
| nothing (the reference) | exit 0, "OK: every certificate checks" | the same |
| 10 bits | exit 1, "FAILED: 16 problems" | as the reference |
| 53 bits | exit 1, "FAILED: 10 problems" | as the reference |
| 512 bits | as the reference | as the reference |
| 10 bits, then the import's 256 bits, second call | as the reference | as the reference |

The first refusal at 53 bits was "REJECTED CLEAN: g/RT-jump: could not certify that the stated interval contains the jump". At 10 bits the first one was
"REJECTED CLEAN: compatible with continuity: the free a7 is not certainly inside its rounding interval".

**2. `chemcert.balance_check` depended on its caller at 10 bits. Repaired.** It too set 256 bits only at import.

| set by the caller | before the repair | after it |
|---|---|---|
| nothing (the reference) | exit 0, "OK: every certificate checks" | the same |
| 10 bits | exit 1, "FAILED: 13 problems" | as the reference |
| 53 bits | as the reference | as the reference |
| 512 bits | as the reference | as the reference |
| 10 bits, then the import's 256 bits, second call | exit 1, "FAILED: 13 problems" | as the reference |

The refusals were "could not certify that the cycle proves the lower bound" and "could not certify the enclosure for 8: A=B". The second call
failed because `log_ball` kept the logarithms of the first call. Now it keeps them together with their precision.

"As the reference" means the same exit code and the same text. The repair is in the functions that other programs call. They run with 256 bits and give
the caller's precision back, also after an exception (`src/chemcert/precision.py`):

- `check`: `verify`, `check_file`, `check_certificates` and `main`. The last three go through one inner function.
- `balance_check`: `verify`, `check_file`, `load`, `open_files`, `main` and the class `Problem`. All but `verify` get the 256 bits when they make a
  `Problem`, which computes its balls at once.

Inner functions such as `ball`, `log_ball`, `interval` and the methods of a `Problem` still compute at the precision of their caller. No bound, no
rule for a verdict and no printed text changed. The commands `python -m chemcert.check` and `python -m chemcert.balance_check` never had the defect:
there nothing comes between the import and the call.

**3. `balance_count_check`, `collision_check`, `collision_total_check` and `count1/tree_check.py`: repaired before these two.** They took their
precision from the import of `balance_check` and had defect 2. Now each of the first three sets 256 bits itself and gives the caller its precision back;
`tree_check.py` runs through the first. The table shows the six cases before the repair. After it, `tests/test_caller_precision.py` finds the answer of
the reference in all six: in the order "after" at all three settings, and in the order "again" at 10 bits.

**4. The command `trial` of `experiments/rhfpsp/check.py` prints other digits at 10 bits. Not repaired.** The answer, the exit code and the log are the same. Only the
printed c_w moves: "0.5993, 0.6510" becomes "0.6006, 0.6524". The results come from worker processes at 128 bits, but `point` (line 394) takes the square
root for the printout in the calling process, at the precision of the caller. The printed number is rounded up, so it is still a true bound. The file is
frozen. The run over the whole grid makes its potential in the calling process first, and that sets 128 bits. We read this in the code and did not run it.

## Who sets a precision at import

- flint: `src/chemcert/check.py` (256) and `src/chemcert/balance_check.py` (256), still, for the search and survey programs that use `ball` and
  `log_ball` and set no precision; `experiments/twoel/h2plus_find.py`, `he.py`, `he_find.py` (400 each),
  `h2_integral.py` (200), `experiments/gaproute/core.py` (128), `experiments/gaproute_bands/gap_model.py`, `experiments/h2_independent/myion.py` (220) and
  `calc.py` (448).
- decimal: `experiments/rhf1/make.py` (80 digits), `rhf1k/make.py` (120), `band1/make.py` (80), `h2_vectors_blind_2/results.py` (90).
  `rhfhcp/kpoint.py` loads `rhf1k/make.py`, so it leaves 120 digits behind.
- mpmath: `rhf1/make.py` (45), `band1/make.py` (60), `band1/compare.py` (30). mpmath is not in the locked environment, and no checker loads it.

No checker computes in decimal. The list is from reading the code.

## Not run, and why

- `rhfblock/kpoint.py`: on a busy machine the reference run was not finished after 101 CPU s, and we had no time left. We know nothing about this one.
- `rhfhcp/kpoint.py` at 512 bits and 200 digits: stopped at the limit of 1500 s, with no answer. The machine was busy and gave the run little time. So we
  cannot say whether it is only that, or whether the checker is slower at this setting. At 53 bits and 28 digits it took 251 s, the reference 237 s.
- The methane frames of vign1: 73 to 78 CPU minutes each, and not in this repository. `check_frame.py` ran on a hydrogen frame.
- The gap of gaproute, which takes hours. `check.check` ran with `skip_gap=True`, so the function `gap` is not covered.
- The ionic certificate of rhf3k, about 9 minutes for one run. We ran a smaller one.
- The whole grids of fcclower, rhfnband and rhfpsp. Each ran on one part: one orbit, one k-point, one k-point. So fcclower and rhfnband end with exit 1 and
  "UNKNOWN", as they should, and the step that combines all parts is not covered. rhfnband and rhfpsp compute each part in new processes, which do not get
  the precision of the caller. So these two rows say little about a caller.
- Programs with no arithmetic that depends on the two precisions: `h2_independent/chord_check.py`, `fcchcp_blind/checks.py` and `checkgap.py`,
  `argon_blind/programs/checks.py`. rhfnonlocal, rhfstrip, rhfscreen and rhflih have only programs that estimate, no checker.
- The programs of gaproute_bands, gaproute_projectors, gaproute_operator and gaproute_steps have no `check.py`. Only their tests ran.

## The tests

`tests/conftest.py` starts every test file at 53 bits, 28 digits and, if mpmath is installed, 15 digits, whatever an import has set.
`TEST_PRECISION=flint=512,decimal=200` sets other values. Programs that a test starts as processes of their own do not read it.

We ran the files of `tests/` one by one at the starting values and at 512 bits with 200 digits. The machine was busy, so many files ran into our time limits.

- 88 of 133 files finished and passed at both settings, with equal numbers of passed and skipped tests.
- 16 passed at the starting values and were not run at 512 bits: `decide`, `energy_claim`, `exit_codes`, `gaproute_bands`, `gaproute_gap`, `gaproute_join`,
  `h2plus_check`, `he_check`, `heh2plus_check`, `ignition_model`, `jacobian_identity`, `molecule_claim`, `nband_zone`, `plain_imports`, `rhfpsp_kpoint`,
  `vign1`.
- 27 did not finish in the first round, or were not run in it. We ran them later, one at a time, on a quieter machine. All 27 passed at the starting
  values, in 2 s to 3 minutes each, with no test skipped once the input files were downloaded. They were not run at 512 bits: `balance_reading`, `band1`,
  `capd_export`, `fcclower`, `gaproute_general`, `gaproute_projectors`, `gaproute_steps`, `h2_check`, `h2_depth_check`, `h2_integrals`, `hehp_check`,
  `ignition_family`, `killed`, `recompute`, `rhfblock_kpoint`, `rhfhcp_kpoint`, `rhfnband`, `rhfnonlocal`, `rhfpsp_check`, `rhfstrip`, `source`,
  `thermo_reading`, `twoel_methods`, `vign1_attack_frame`, `vign1_check_frame`, `vign1_reduction`, `vign1_unknown`.
- `test_explicit_bound.py`: 5 of 14 tests failed at 53 bits, all passed at 512. Its own helper `averages` forms products before `explicit/bound.py`
  sets the precision. `explicit/check.py` sets it before it forms them, so the test was at fault. It now sets the 128 bits of `bound.py` itself. All
  14 pass now at the starting values. At 512 bits the file was not run again.
- `test_gaproute.py`: 11 of 75 tests failed at 53 bits, because they call parts of `gaproute/core.py`, which sets 128 bits only at import. `check.check` sets
  them at every call, so the test was at fault. It now sets 128 bits itself. All 75 pass
  now at the starting values. At 512 bits the file was not run.

Four test files are newer than these 133: `gaproute_ends`, `gaproute_lemma6`, `gaproute_wedges`, `vign1_no_nitrogen`. Three others have changed since:
`ignition_records`, `vign1_cases`, `vign1_left_out`. All seven passed at the starting values. They were not run in this form at 512 bits.

Three more test files relied on what an import had left, and now set their precision themselves: `test_certificates.py`, `test_field_table.py` and
`test_collision_falloff.py`. Since the repair of defects 1 and 2 the first needs this no more. The second needs it only where it calls the search,
which sets no precision: at 53 bits the search finds no certificate for the jumps of ln Kc. The third calls inner functions and keeps it.

`tests/test_caller_precision.py` is the permanent test, for the checkers that take a few seconds: fourteen cases with
four comparisons each, and the entry functions of defects 1 and 2 inside one process, also after an exception. The whole file took 219 s on a busy machine. The others take more than 10 s per case and have no permanent test.
