# Files for a second checker of the crystal energies

There are two claims for each crystal, GAP and ENERGY (`SPEC.md`, section 2). A second rigorous checker of them is to be written by somebody
who has seen neither our programs nor our numbers. This folder holds what we give them, what we keep to compare with, and the second checker of GAP:
`second_gap.py`. **There is no second checker of ENERGY**, so the energy intervals still rest on our programs alone.

The second checker is independent of ours in code, libraries and arithmetic; in the mathematics only as far as its author rechecked our proofs.
It gives the same verdict as our programs on all seven files we have. `expected.md`, section 5, has the comparison and its limits.

| file | what it is | hand over? |
|---|---|---|
| `SPEC.md` | the model, the two claims to decide, the file formats, theorems with proofs, the output | yes |
| `cases/` | four small trial files; for two of them the gap claim is false | yes, without saying which |
| the large trial files | not in git; names and sha256 in `expected.md`, section 2 | yes |
| `expected.md` | our results, and the source of every statement of `SPEC.md` | **never** |
| `results/` | records of our programs for `argon-a` and `diamond-a`; both claims are proved for both | **never** |
| `attack_gap.md` | the report of an attack on `second_gap.py`, made in a clean room by another model | **never** |
| `second_gap.py` | the second checker of GAP, as it came out of the clean room. Do not edit it: its sha256 is the evidence | no |
| `second_gap.py.clean.json` | who wrote it, when, from which files (sha256), and its own sha256 | no |
| `make_cases.py` | makes `cases/`, deterministic, one thread | no |
| `float_from_spec.py` | a float test of `SPEC.md`, written from its text alone. It proves nothing | no |
| `README.md` | this page | no |

**Never** means: not to any clean room, for any task. These files contain our results or a comparison with them. Nothing about a comparison goes into
`SPEC.md` either.

## How to run the second checker

It needs Python, `g++`, and a file `numpy.zip` beside it: a ZIP of the folders `numpy` and `numpy.libs` of NumPy for that Python. It unpacks the ZIP into a
temporary folder next to itself. `numpy.zip` is not in git. We used NumPy 2.5.5; the sha256 of our ZIP is in `second_gap.py.clean.json`. So copy
`second_gap.py`, `numpy.zip` and the trial files into an empty folder, and run there:

    python3 second_gap.py argon-a.xz 3/5
    python3 second_gap.py selftest 0

The second argument is β′, as a fraction or a decimal. The last line is PROVED or UNKNOWN. `selftest` needs a second argument too, and ignores it;
without one it stops with a usage error. It reads `argon-a.xz` and `diamond-a.xz` from the current directory and ends with "selftest passed".
`--threads 2` is allowed; the default is 1. A run takes about 10 s or less and up to 0.8 GB.

## How our records are made

From the root of the repository, one process with one thread:

    uv run python experiments/gaproute_bands/join.py experiments/second_checker/cases/argon-a.xz --beta 0.6 --nu 0.4 --degree 6 --record experiments/second_checker/results/argon-a.json
    uv run python experiments/diamond_energy/join.py experiments/second_checker/cases/diamond-a.xz --beta 2.1 --nu 2.05 --record experiments/second_checker/results/diamond-a.json

The run that wrote `argon-a.json` computed the whole gap half and read 28 parts of its energy half, all of the first wedge, from an earlier, unfinished run
of the same programs; so its verdict ends with "if the parts read from the state directory are right". The record lists these parts under
`parts_read_from_state`. `diamond-a.json` was made in one run.

`tests/test_second_checker_spec.py` compares the conventions of `SPEC.md` with our programs, and the float program with these records.
`tests/test_second_gap.py` compares each error term of `second_gap.py` with a direct value, and checks the norm of our own projector columns. It needs `g++`
and takes about 80 s.
