# What our programs claim, and what you have to trust

<!-- Made from the files in notes/claims/. To add or change a claim, edit those: the head of tools/claims_page.py says how. -->

Work in progress; nothing here is peer reviewed. `tests/test_claims.py` compares this page with the code: the names of the claims, the list of checkers, the files each checker runs, the outside packages and the links. It cannot check whether the sentences are true.

What failed, the mistakes we corrected and the open mathematical questions are in the [research ledger](ledger.md).

## What the answers mean

Most results here are made by two programs. A search finds a certificate, a file of numbers. A checker reads the certificate and decides whether it proves the claim.

- **VERIFIED** (some programs print PROVEN, or "exactly N levels ... PROVEN"): the claim holds under the assumptions listed with it, and the checker accepted the proof.
- **REFUTED**: the claim is false under the same assumptions, and the checker accepted the proof of that. It never means that a mechanism or a method is wrong.
- **UNKNOWN**: neither was proved. It says nothing about the claim. In `vign1`, `twoel` and `rhfnband` it is also the answer to a certificate that proves too little.
- **accepted / REJECTED** are about the certificate, not about the claim. A certificate that says UNKNOWN is accepted with "no claim made". REJECTED means that the certificate does not prove what it says; the claim may still be true.
- **An interval, no verdict**: some programs only bound a number. The answer is the interval. How narrow it is, is for you to judge.

If two of our own checks disagree, that is a failure of ours and not a kind of answer.

"Our files" in each block are all files of ours that the checker runs. An error in any of them could make a false claim pass. The programs for helium crystals can also load files that we do not trust, such as a float eigensolver, into the same process. They are listed separately: their results are checked, but we assume that they do not alter the checker itself. That they need no trust is our reading of the code, not something the test proves. Python and its standard library are trusted everywhere.

**The same reader in search and checker.** For every claim about a chemistry file (the blocks with the line "Shared reader: yes", and `vign1`), search and checker read the file with the same code: `reader.py`, `mechanism.py`, `yaml_reader.py`, `transport.py`. A file that is misread is misread by both, and neither notices. This has happened: the reader dropped, without a remark, a reaction that starts with a species named SPEC or SPECIES. Found and repaired on 29 December 2026; the published certificates were checked again and no verdict changed ([survey](survey.md), [ignition delay](validated-ignition.md#4-certificates)). We compared the reader with Cantera's on the files used ([thermo](gri30-thermo.md#sources), [mechanisms](survey.md#is-the-reader-right-comparison-with-cantera)).

### Exit codes

They differ between programs. An internal error is an exception that the program does not expect, or a package that cannot be imported. It says nothing about the claim. Most programs then end with 3: the last line on stderr is "INTERNAL ERROR, nothing proven: ...", and stdout has no verdict. An answer that cannot be written, for example to a full disk, is an internal error too. Some programs do not catch it. Python then ends them with 1, which is also one of their answers; the table calls this a crash.

| Program | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
