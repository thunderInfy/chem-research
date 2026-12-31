# A blind recomputation of the ignition cases

`result.json` is the answer of a language model that was given the model and not our program or our numbers. It is unchanged.

    sha256  f6c0327eb98e2d8bc5ddd8ffabaef463fa9c91ca646ef8a5ec835d8bfa42341d

**The task.** From the text of the model alone: compute f in states A and B for both mechanisms and the three ignition delays, with its own program, and list the places where the text left a choice.

**What it saw.** Part 1 of `notes/ignition-model.md` as of commit afac2f1, with our values and results removed. The four mechanism files, with the SHA-256 digests given in that note. NumPy, SciPy and python-flint.

**What it did not see.** This repository, our code, our values, our intervals. Web search was off. The log of its 39 tool calls has no network client and no path outside its work folder. This was judged from the log. The machine itself was not cut off from the network.

| | |
|---|---|
| Engine | Codex CLI, `codex-cli 0.177.3` |
| Model | `gpt-6.3-astra` |
| Reasoning effort | high |
| Finished | 2026-12-30, 20:28 UTC |

**In the file.** `delays`: the three delays with error estimate, method and tolerance. `states`: dT/dt and omega of the free species in states A and B, and the base species in state B. `choices`: where the text left a choice, and what it chose. `checks`: its own tests. `not_done`: what it says is missing. `program`: its source code.
Its copy of the text had other section numbers: what it calls 1.8 is section 1.9 of the note.

**What it is not.** It is no second checker. Its delays are floats with error estimates, not proofs. The mechanism files, the constants and the meaning of the model are the same as ours. Both sides were written by language models.

`tests/test_vign1_blind.py` compares the file with the two notes. What the agreement shows and what it does not is in `notes/validated-ignition.md`, "A blind recomputation".

# A reading of the family proof and its checker

`family_reading.json` is the report of a language model that read the proof for a family of mechanisms and its checker. It is unchanged. It is not a blind recomputation: the reader had our proof, our code and one of our certificates in front of it.

    sha256  9a4788e1fb292ac52ba37ec539a578cc7ae32d29a1ebe001844cb751af82451e

**The task.** Read the proof in `notes/ignition-family.md`, for both kinds of certificate, and the program `check_family.py`, and look for errors and for a way to a false interval.

**What it saw.** From commit 4206587: `notes/ignition-family.md`, `notes/validated-ignition.md`, `notes/ignition-model.md`; `check_family.py`, `family.py`, `check.py`, `check_frame.py` and `reactor.py` of `experiments/vign1`; `outward.py` and `source.py` of `src/chemcert`. The hydrogen certificate for δ = 1e-6, which is not in the repository; its digest is in section 8 of the first note. `family_reading.json.clean.json` lists all files with their SHA-256.

**What it did not see.** python-flint, the other modules of `chemcert`, the mechanism and thermo files, the search, the tests, the other certificates. Web search was off. The machine itself was not cut off from the network.

| | |
|---|---|
| Engine | Codex CLI, `codex-cli 0.177.3` |
| Model | `gpt-6.3-astra` |
| Reasoning effort | high |
| Finished | 2026-12-31, 05:35 UTC |

**In the file.** `proof_componentwise`, `proof_frame`, `code`: its verdict on each, "correct" for all three. `findings`: five remarks, all with the severity "wording". `cases_tried`: the steps of the proofs and the code it went through, and what it computed, namely conditions of the certificate in fractions, and small made-up systems with replacements for python-flint and the missing modules. `not_checked`: what it left out.

**What came of it.** Findings 1 to 4 were right and are corrected, in the two notes and in the text that `check_family.py` prints. Following a remark under `not_checked`, `check_family.py` now decides whether δ > 0 on the exact fraction and not on a ball. Finding 5, a file name with a line break can add an output line that starts with VERIFIED, was right and is repaired: `check.py`, `check_frame.py` and `check_family.py` print such characters as escapes, and a test for each uses such a name. The reader has not seen these changes.

**What it is not.** It verified no certificate: it did not run the production checker. `check_frame.py` does not check δ, so for the moving frame only the proof was read; there is no program for a family there. A language model's reading is not a proof check by a person.

# A reading of the check of the Jacobian and of the kinetics theorems

`jacobian_theorems_reading.json` is the report of a language model that read two notes, one program and one test. It is unchanged. It is not a blind recomputation: the reader had our text and part of our code in front of it. The line numbers in it are those of the version that it read.

    sha256  94cdd1f6b409ad273f11161f597ed4ceee70091dc7c7f47ceab8408e8b90cad0

**The task.** Check the proposition on the Jacobian in section 1.10 of `notes/ignition-model.md` and whether the test does what the text says; read the theorems K1 to K5 as a mathematician who does not trust them; and give a verdict and findings with place, reason and repair.

**What it saw.** Four files, as they were on 31 December 2026 before the repairs: `notes/ignition-model.md`, `notes/theorems-kinetics.md`, `experiments/vign1/reactor.py`, `tests/test_jacobian_identity.py`. `jacobian_theorems_reading.json.clean.json` lists them with their SHA-256.

**What it did not see.** The mechanism, thermo and transport files, the readers of these files, the certificates, the logs and records, `check.py`, `check_frame.py`, `check_family.py` and `family.py`, the other tests, and this repository. Web search was off. The log of its 16 tool calls names no path outside its work folder. This was judged from the log. The machine itself was not cut off from the network.

| | |
|---|---|
| Engine | Codex CLI, `codex-cli 0.177.3` |
| Model | `gpt-6.3-astra` |
| Reasoning effort | high |
| Finished | 2026-12-31, 11:08 UTC |

**In the file.** `task_a`: its verdict on the proposition, "correct" for both parts, and on the test. `theorems`: its verdict on K1 to K5: "correct" for K1, K2 and K3, "unclear" for K4 and K5. `findings`: 13, of which four are false statements, four gaps in a proof, one a missing hypothesis and four wording. `cases_tried`: what it went through and computed, with small made-up mechanisms. `not_checked`: what it left out.

**What came of it.** We checked each finding and found all 13 right. The most important one is number 5: the proofs of K4 and K5 used a positive heat capacity, and the programs show only that it is not zero. This is repaired on paper and with a new test, without a change of a program, a certificate or a number. The answer to each finding is in `notes/theorems-kinetics.md`, "Third reading". The reader has not seen the repairs, so its "unclear" for K4 and K5 stands as its verdict on the version it read.

**What it is not.** It verified no number that comes from a record, no certificate and no hash. A language model's reading is not a proof check by a person.

# A reading of the repaired ignition theorems

`repaired_theorems_reading.json` is the report of a language model that read the ignition part of `notes/theorems-kinetics.md` after the repairs of the reading above. It is unchanged. It is not a blind recomputation: the reader had our text and part of our code in front of it. The line numbers in it are those of the version that it read.

    sha256  163957a6822ea265f1a7cd735b2cc8a863dbf0ff8c29e5a1412e26300b818d0f

**The task.** Do the proofs of Lemmas 1 to 3 and of the theorems K4 and K5 again, step by step. For each inequality that the note leaves to a program, say whether the program tests it, for all pieces and variables. Try to build a counterexample to each lemma, with numbers. Say whether a gap is missing from the list of gaps, or is called closed and is open. K1 to K3 were not part of it.

**What it saw.** Nine files, as they were at commit be0db64: `notes/theorems-kinetics.md`, `notes/ignition-model.md`, `notes/ignition-family.md`; `reactor.py`, `check.py`, `check_frame.py`, `check_family.py` and `family.py` of `experiments/vign1`; `tests/test_jacobian_identity.py`. From the first note we had cut the sections "Second reading" and "Third reading". `repaired_theorems_reading.json.clean.json` lists the files with their SHA-256.

**Not fully blind.** The task said that the note had been read twice and repaired. The text itself still named earlier findings, for example in the gaps G13 and G14. We asked the reader to check the repairs and not to trust them.

**What it did not see.** The mechanism and thermo files, the certificates, the logs and records, the readers of the files and the other modules of `chemcert`, python-flint, the other tests, `tests/test_start_in_domain.py` among them, and this repository. Web search was off. The log of its 18 tool calls names no path outside its work folder. This was judged from the log. The machine itself was not cut off from the network.

| | |
|---|---|
| Engine | Codex CLI, `codex-cli 0.177.3` |
| Model | `gpt-6.3-astra` |
| Reasoning effort | high |
| Finished | 2026-12-31, 21:21 UTC |

**In the file.** `verdicts`: "correct" for Lemmas 1, 2 and 3, "unclear" for K4 and K5. For K4 it writes that the mathematical implication checks out and that it cannot establish the numerical premise from these files. For K5 it writes that the argument works, conditional on the four certificate checks and the model data. `findings`: 9, of which four are false statements, three places where a program differs from the text, and two wording. `cases_tried`: what it went through and computed, with small made-up systems. `not_checked`: what it left out.

**What came of it.** We checked each finding and found all 9 right. No program, no certificate and no interval changed. The text is repaired in the three notes, one test is sharper and two are new. One of them, `tests/test_declared_ranges.py`, checks what no program checks: the temperature range of a species that the programs drop. The answer to each finding is in `notes/theorems-kinetics.md`, "Fourth reading". The reader has not seen the repairs, and nobody else outside the team has read them. "Unclear" stands as its verdict on K4 and K5.

**What it is not.** It verified no certificate, no record and no input file, and it did not run our checkers or tests. It is by the same model as the readings above, so it is not independent of them in that sense. A language model's reading is not a proof check by a person.
