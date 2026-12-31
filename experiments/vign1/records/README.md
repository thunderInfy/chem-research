# Outputs of the checkers for the ignition delays K4b, K4c and K5a to K5d

Each `.log` is what a checker printed, unchanged; there was no path of our machine to remove. The methane logs only have other file names. `records.json` has for each run the command, start and end, CPU time, SHA-256 and size of the certificate, the SHA-256 of the log and of every trusted file and input at that run.
The theorems are in [theorems-kinetics.md](../../../notes/theorems-kinetics.md).

| Theorem | Log | Checker | Run (UTC) | Certificate, bytes | Certificate, SHA-256 |
|---|---|---|---|---|---|
| K4b | `methane-1atm.log` | `check_frame.py` | 2026-12-31 02:36 to 04:19 | 23365319 | `c98f37c1e6a2cd36ef9d100f61e761cb9adb579148f4bc62bb56cf4f2aa40205` |
| K4c | `methane-10atm.log` | `check_frame.py` | 2026-12-31 06:25 to 07:14 | 21479720 | `392dfca3c0a79a334ac9c6edc24bf91af6added38955d7841043f35a753b2a48` |
| K5a | `hydrogen-family-1e-10.log` | `check_family.py` | 2026-12-31 10:50 to 10:51 | 538273 | `8ea8580a29343f1e4d98cb0a565e4c817ac89b66ee99bcec7990bbfc3cee4c50` |
| K5b | `hydrogen-family-1e-8.log` | `check_family.py` | 2026-12-31 10:51 to 10:52 | 567110 | `a6dd410716e5fa1558be60563d7304994f7a91fc77712b10a02a9961c7bc209a` |
| K5c | `hydrogen-family-1e-6.log` | `check_family.py` | 2026-12-31 10:52 to 10:52 | 596020 | `10f02c65c3267f397f0177ed03c570b0de22a6ec346a8eec3fbfe6536e0c1ca1` |
| K5d | `hydrogen-family-4e-6.log` | `check_family.py` | 2026-12-31 10:52 to 10:53 | 605611 | `dfc31405a2132181da938007bc53de71a3f8417338a7febae35cb50fb6222569` |

**Trusted files.** All runs used the same versions of the files that they share.

Trusted files changed since these runs: none.

`tests/test_ignition_records.py` compares the hashes in `records.json` with the files in the repository. If one of them changes, the test fails until the line above names it (paths in backticks). From then on the logs are runs of the older version, not of the file in the repository.

**When the hashes were taken.** For the methane runs a script wrote them down before each check, and again after the one at 1 atm. For the family runs they were taken before and after each check and agree. The checkers do not print the hashes of their own files, so these come from the scripts around them.

**What these records do not show.**

- The certificates are not here. A log can be compared with a certificate that was made again, by its SHA-256. The commands that make them are in section 8 of [validated-ignition.md](../../../notes/validated-ignition.md) and section 8 of [ignition-family.md](../../../notes/ignition-family.md). The searches use floats, so another machine may give other bytes; then the new certificate needs its own check and may give another interval.
- A log is text. The tests find a changed digit, but not a log that was forged together with its hash. Only a run of the checker decides.
- The versions of Python and the packages are not in the logs. For the methane runs they are in validated-ignition.md; the family runs used python-flint 0.9.0.
- The lines on margins and tightest places are plain doubles, for information.
