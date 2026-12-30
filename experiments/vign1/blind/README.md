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
