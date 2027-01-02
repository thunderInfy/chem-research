In the first row, 2 covers a chemistry file that opens but that our reader refuses, for example for a unit it does not support: with the reading options of the certificate the file cannot be used, so the claim is not tested. A certificate that is no JSON, or that was made for another file (its sha256 differs), is REJECTED and gives 1.

So 0 from `chemcert.check` and the others in its row, from `chemcert.energy_claim` or from `chemcert.molecule_claim` does not mean VERIFIED, and 0 from `second_gap.py` does not mean PROVED: read the output. Where the table says "crash", 1 can also be a crash: read the last line. A program that runs out of memory or is killed from outside cannot catch that reliably, so it may end with any other code. In the programs of `chemcert` other than `energy_claim`, `molecule_claim` and the six in `chemcert.twoel`, in the `check.py` of `rhf1`, `rhf1k`, `band1`, `rhf3`, `rhf3k` and `rhfpsp`, and in the three programs of `vign1` that check a certificate, an error of ours that looks like a malformed certificate, for example a `KeyError` while one is checked, is still answered with REJECTED, UNKNOWN or malformed and 1, never with an accepted certificate. `fcclower/check.py` answers such an error with malformed and 2 while it reads the certificate; later it is a crash.

Three more errors of ours do not end with 3. None of them is an acceptance.

- If `chemcert.source` itself cannot be imported, the programs that use it (those of `chemcert` and `vign1`, and `fcchcp/decide.py`) end with 1 and a traceback, without a verdict.
- If a worker process of `rhfnband/check.py` dies at its start with code 1, the answer is UNKNOWN and 1: the program takes it for a worker that could not read the input files.
- In the programs of `chemcert` and `vign1` and in `fcchcp/decide.py`, an `OSError` after the imports that names a file gives 2 with that name, also if the file is not an input. A missing record of ours in `energy_claim` and a missing certificate of ours in `molecule_claim` still give 3.

## Overview

| Claim | Answer | Checker |
|---|---|---|
