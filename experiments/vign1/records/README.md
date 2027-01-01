# Outputs of the checkers for the ignition delays K4b, K4c, K5a to K5d and those of the two reduced methane mechanisms

Each `.log` is what a checker printed, unchanged; there was no path of our machine to remove. The methane logs only have other file names. `records.json` has for each run the command, start and end, CPU time, SHA-256 and size of the certificate, the SHA-256 of the log, of the inputs and of the trusted files at that run, except three files that are named below.
The theorems are in [theorems-kinetics.md](../../../notes/theorems-kinetics.md). The runs named by a case belong to [reduction-error.md](../../../notes/reduction-error.md), and case 1, 2, 3 are the cases there. "Reduced" is the mechanism without 120 reactions (sections 1 to 4 there), "no N" the one without the 106 reactions that change a species with N (sections 6 and 7). They have no theorem number.

| Theorem or case | Log | Checker | Run (UTC) | Certificate, bytes | Certificate, SHA-256 |
|---|---|---|---|---|---|
| K4b | `methane-1atm.log` | `check_frame.py` | 2026-12-31 02:36 to 04:19 | 23365319 | `c98f37c1e6a2cd36ef9d100f61e761cb9adb579148f4bc62bb56cf4f2aa40205` |
| K4c | `methane-10atm.log` | `check_frame.py` | 2026-12-31 06:25 to 07:14 | 21479720 | `392dfca3c0a79a334ac9c6edc24bf91af6added38955d7841043f35a753b2a48` |
| K5a | `hydrogen-family-1e-10.log` | `check_family.py` | 2026-12-31 14:20 to 14:20 | 538273 | `8ea8580a29343f1e4d98cb0a565e4c817ac89b66ee99bcec7990bbfc3cee4c50` |
| K5b | `hydrogen-family-1e-8.log` | `check_family.py` | 2026-12-31 14:20 to 14:21 | 567110 | `a6dd410716e5fa1558be60563d7304994f7a91fc77712b10a02a9961c7bc209a` |
| K5c | `hydrogen-family-1e-6.log` | `check_family.py` | 2026-12-31 14:21 to 14:21 | 596020 | `10f02c65c3267f397f0177ed03c570b0de22a6ec346a8eec3fbfe6536e0c1ca1` |
| K5d | `hydrogen-family-4e-6.log` | `check_family.py` | 2026-12-31 14:21 to 14:22 | 605611 | `dfc31405a2132181da938007bc53de71a3f8417338a7febae35cb50fb6222569` |
| case 1, reduced | `methane-1atm-reduced.log` | `check_frame.py` | 2026-12-31 06:09 to 07:05 | 10601754 | `a40365f501d2cdb6cfa37211e8b99a0bc2810740e5185efdb40cf43504734865` |
| case 2, reduced | `methane-10atm-reduced.log` | `check_frame.py` | 2026-12-31 07:59 to 08:35 | 9317047 | `21e10c83ddcc9f9168c3dc1ec03672a97e46f5fdcb6a5ec97dc68b3a135a5702` |
| case 3, reduced | `methane-1800K-reduced.log` | `check_frame.py` | 2026-12-31 09:19 to 10:07 | 8903948 | `74495865ccb8f79958da1bcde1f67206bac748310af3d7a420eebb7ef6684009` |
| case 3, full | `methane-1800K.log` | `check_frame.py` | 2026-12-31 12:40 to 13:41 | 20733973 | `953c798ae4e4c4b42000fa760a451cdcd72daa573f52fcd49453b08f1f8437fe` |
| case 1, no N | `methane-1atm-no-n.log` | `check_frame.py` | 2027-01-01 01:53 to 05:53 | 11640783 | `7be12619011a1e03d99d0e65daf91ed92608cfc03d3151613e2cfe83cbe9cb43` |
| case 2, no N | `methane-10atm-no-n.log` | `check_frame.py` | 2027-01-01 06:44 to 07:16 | 10450249 | `b4389d372fc259997f972edb96c80c7e35c7b9a32d3315b7969eef18a4a0ace0` |
| case 3, no N | `methane-1800K-no-n.log` | `check_frame.py` | 2027-01-01 08:54 to 12:03 | 9911302 | `8514080e9872cf9cf3d42013a52a535642e757ede8e14cd5345dc74eb78c5a9f` |

The interval of d = (tau_reduced - tau_full) / tau_full comes from two of these logs. No certificate is read for it.

| Case | Output of `reduction_error.py` | From | Verdict for abs(d) <= 1e-3 |
|---|---|---|---|
| 1 | `reduction-1atm.log` | `methane-1atm-reduced.log`, `methane-1atm.log` | REFUTED |
| 2 | `reduction-10atm.log` | `methane-10atm-reduced.log`, `methane-10atm.log` | REFUTED |
| 3 | `reduction-1800K.log` | `methane-1800K-reduced.log`, `methane-1800K.log` | VERIFIED |
| 1, no N | `reduction-1atm-no-n.log` | `methane-1atm-no-n.log`, `methane-1atm.log` | VERIFIED |
| 2, no N | `reduction-10atm-no-n.log` | `methane-10atm-no-n.log`, `methane-10atm.log` | VERIFIED |
| 3, no N | `reduction-1800K-no-n.log` | `methane-1800K-no-n.log`, `methane-1800K.log` | VERIFIED |

The first three outputs were made again on 31 December 2026, after `reduction_error.py` got a clearer wording for the width of d. Nothing else in them changed.

These six take less than a second each, so the test runs them again and compares every byte. That is why `records.json` has no time and no file hashes for them.

**Trusted files.** The six methane runs of 2026 used the same versions of the trusted files, except `check.py`. The four of them named by a case used a later version of it, which can leave reactions out of a mechanism. That is the only difference between these two versions. The family runs and the three "no N" runs came after them and used the next versions. None of the 13 runs used the six files of the next line as they are now.

Trusted files changed since these runs: `experiments/vign1/check.py`, `experiments/vign1/check_family.py`, `experiments/vign1/check_frame.py`, `experiments/vign1/reactor.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`.

Trusted files that these records do not name: `src/chemcert/__init__.py`, `src/chemcert/precision.py`, `src/chemcert/yaml_reader.py`.

The list of files at the runs was written by hand and missed `__init__.py`, which has one line of text, and `yaml_reader.py`, which reads only YAML files; no run had one. Git shows no change of these two since 30 December 2026. `precision.py` did not exist at the runs. So we have no hash of these three at the runs. `recheck_methane.py` now asks Python which of our files a checker loads, and writes down the hashes of all of them.

On 1 January 2027, after all 13 runs, the programs learned to refuse more:

- `reactor.py` refuses a start at which the heat capacity of the gas is not positive, in exact fractions.
- `reactor.py` forms the temperature range from all species that the mechanism declares, also from one that takes no part. It refuses a declared species without thermo data.
- The three checkers refuse a file that lacks the entries of their certificates, and say so.

On the same day `src/chemcert/check.py` and `src/chemcert/balance_check.py` changed too. Their own entry functions now run with 256 bits and give the caller's precision back ([caller-precision.md](../../../notes/caller-precision.md)); `precision.py` does that. The ignition checkers take only constants, an error class and the functions `exact` and `require` from these two files, and set their precision themselves.

No computation of an enclosure, no bound and no certificate format changed. The four certificates of K5 were checked with the new files on 1 January 2027: the same verdicts, and every digit of the intervals is the same, in fractions and in decimals. After the change of the two files under `src/`, on the same day, `recheck_methane.py --hydrogen` checked them once more, with the same result, and hashed all 13 trusted files. The outputs of both checks are not in the records yet. The nine methane certificates were not checked again. `experiments/vign1/recheck_methane.py` does that; it takes about 6.5 hours of CPU time.

Between the six methane runs of 2026 and the seven later runs this had changed: `check.py` can leave reactions out (since K4b and K4c), `check.py` and `check_frame.py` print control characters in file names and in texts of the certificate as escapes, and the comments at the head of `check.py` and `reactor.py` are corrected (since all six). No computation for a certificate without the rule `leave_out` changed. So each "no N" case compares two outputs from different versions of these three files.

`tests/test_ignition_records.py` compares the hashes in `records.json` with the files in the repository. If one of them changes, the test fails until the line above names it (paths in backticks). From then on the logs are runs of the older version, not of the file in the repository.

**When the hashes were taken.** For K4b and K4c a script wrote them down before each check, and again after the one at 1 atm. For the seven runs named by a case they were taken before and after each check and agree. For the family runs they were taken before and after each check and agree. The checkers do not print the hashes of their own files, so these come from the scripts around them.

**What these records do not show.**

- The certificates are not here. A log can be compared with a certificate that was made again, by its SHA-256. The commands that make them are in section 8 of [validated-ignition.md](../../../notes/validated-ignition.md) and section 8 of [ignition-family.md](../../../notes/ignition-family.md). The searches use floats, so another machine may give other bytes; then the new certificate needs its own check and may give another interval.
- A log is text. The tests find a changed digit, but not a log that was forged together with its hash. Only a run of the checker decides.
- The versions of Python and the packages are not in the logs. For K4b and K4c they are in validated-ignition.md; the family runs used python-flint 0.9.0. For the runs named by a case they are not recorded here.
- The lines on margins and tightest places are plain doubles, for information.
