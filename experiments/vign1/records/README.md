# Outputs of the checkers for the ignition delays K4b, K4c, K5a to K5d and those of the reduced methane mechanism

Each `.log` is what a checker printed, unchanged; there was no path of our machine to remove. The methane logs only have other file names. `records.json` has for each run the command, start and end, CPU time, SHA-256 and size of the certificate, the SHA-256 of the log and of every trusted file and input at that run.
The theorems are in [theorems-kinetics.md](../../../notes/theorems-kinetics.md). The runs named by a case belong to [reduction-error.md](../../../notes/reduction-error.md), and case 1, 2, 3 are the cases there. They have no theorem number.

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

The interval of d = (tau_reduced - tau_full) / tau_full comes from two of these logs. No certificate is read for it.

| Case | Output of `reduction_error.py` | From | Verdict for abs(d) <= 1e-3 |
|---|---|---|---|
| 1 | `reduction-1atm.log` | `methane-1atm-reduced.log`, `methane-1atm.log` | REFUTED |
| 2 | `reduction-10atm.log` | `methane-10atm-reduced.log`, `methane-10atm.log` | REFUTED |
| 3 | `reduction-1800K.log` | `methane-1800K-reduced.log`, `methane-1800K.log` | VERIFIED |

These three outputs were made again on 31 December 2026, after `reduction_error.py` got a clearer wording for the width of d. Nothing else in them changed.

These three take less than a second each, so the test runs them again and compares every byte. That is why `records.json` has no time and no file hashes for them.

**Trusted files.** All methane runs used the same versions of the trusted files, except `check.py`. The four runs named by a case used a later version of it, which can leave reactions out of a mechanism. That is the only difference between these two versions. The family runs came last and used the files as they are now.

Trusted files changed since these runs: `experiments/vign1/check.py`, `experiments/vign1/check_frame.py`, `experiments/vign1/reactor.py`.

This is about the methane runs. What changed: `check.py` can leave reactions out (since K4b and K4c), `check.py` and `check_frame.py` print control characters in file names and in texts of the certificate as escapes, and the comments at the head of `check.py` and `reactor.py` are corrected (since all methane runs). No computation for a certificate without the rule `leave_out` changed. The methane checks were not run again with the files as they are now.

`tests/test_ignition_records.py` compares the hashes in `records.json` with the files in the repository. If one of them changes, the test fails until the line above names it (paths in backticks). From then on the logs are runs of the older version, not of the file in the repository.

**When the hashes were taken.** For the methane runs a script wrote them down before each check, and again after the one at 1 atm. For the four runs named by a case they were taken before and after each check and agree. For the family runs they were taken before and after each check and agree. The checkers do not print the hashes of their own files, so these come from the scripts around them.

**What these records do not show.**

- The certificates are not here. A log can be compared with a certificate that was made again, by its SHA-256. The commands that make them are in section 8 of [validated-ignition.md](../../../notes/validated-ignition.md) and section 8 of [ignition-family.md](../../../notes/ignition-family.md). The searches use floats, so another machine may give other bytes; then the new certificate needs its own check and may give another interval.
- A log is text. The tests find a changed digit, but not a log that was forged together with its hash. Only a run of the checker decides.
- The versions of Python and the packages are not in the logs. For the methane runs they are in validated-ignition.md; the family runs used python-flint 0.9.0.
- The lines on margins and tightest places are plain doubles, for information.
