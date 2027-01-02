# Files for a second checker of the crystal energies

A second rigorous checker of the argon and diamond intervals is to be written by somebody who has seen neither our programs nor our
numbers. This folder holds what we give them, and what we keep to compare with. It does not contain a second checker.

| file | what it is | hand over? |
|---|---|---|
| `SPEC.md` | the model, the two claims to decide, the file formats, theorems with proofs, the output | yes |
| `cases/` | four small trial files; for two of them the gap claim is false | yes, without saying which |
| the large trial files | not in git; names and sha256 in `expected.md`, section 2 | yes |
| `expected.md` | our results, and the source of every statement of `SPEC.md` | **never** |
| `results/` | records of our programs for `argon-a` and `diamond-a`; both claims are proved for both | **never** |
| `make_cases.py` | makes `cases/`, deterministic, one thread | no |
| `float_from_spec.py` | a float test of `SPEC.md`, written from its text alone. It proves nothing | no |
| `README.md` | this page | no |

How the records are made, from the root of the repository, one process with one thread:

    uv run python experiments/gaproute_bands/join.py experiments/second_checker/cases/argon-a.xz --beta 0.6 --nu 0.4 --degree 6 --record experiments/second_checker/results/argon-a.json
    uv run python experiments/diamond_energy/join.py experiments/second_checker/cases/diamond-a.xz --beta 2.1 --nu 2.05 --record experiments/second_checker/results/diamond-a.json

The run that wrote `argon-a.json` computed the whole gap half and read 28 parts of its energy half, all of the first wedge, from an earlier, unfinished run
of the same programs; so its verdict ends with "if the parts read from the state directory are right". The record lists these parts under
`parts_read_from_state`. `diamond-a.json` was made in one run.

`tests/test_second_checker_spec.py` compares the conventions of `SPEC.md` with our programs, and the float program with these records.
