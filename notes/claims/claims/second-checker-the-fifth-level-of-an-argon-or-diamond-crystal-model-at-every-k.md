Number: 340

| [Second checker: the fifth level of an argon or diamond crystal model at every k](#second-checker-the-fifth-level-of-an-argon-or-diamond-crystal-model-at-every-k) | lower bound of a level | `second_checker/second_gap.py` |

### Second checker: the fifth level of an argon or diamond crystal model at every k

A model of another family has read this; no person outside the team has.

- **Names in the code:** none; the program is the kind.
- **Meaning:** The same kind of claim as in the blocks for `gaproute_bands/gap.py` and `diamond_gap.py`, decided by a program that shares no code with them. For a trial file and a number β': λ₅(H_w(k)) ≥ β' for every k and for every potential w in a small class around the potential of the density in the file. The class has the exact potential in it, and the same potential rounded to 2⁻⁵⁶ and cut. The models are the argon and the diamond of those blocks. The exact statement is the claim GAP in [SPEC.md, section 2](../experiments/second_checker/SPEC.md#22-gap).
- **Answer:** PROVED or UNKNOWN, on the last line, with β' as a fraction and the sha256 of the file. It never says that a stated β' is wrong. Our runs: PROVED for five files and UNKNOWN for two whose claim is false in floats, the same verdicts as our own programs ([the seven runs](../experiments/second_checker/expected.md#52-the-seven-runs)).
- **What it does not say:** Nothing about real argon or diamond, and no energy. The density is not shown to be self-consistent or nonnegative. It proves no gap between the fourth and the fifth level, because it does not bound λ₄. β' has a meaning only together with w₀ = 0. Equal verdicts of two programs are weak evidence for the small error terms; the tests compare each of these with a direct value.
- **Program:** `experiments/second_checker/second_gap.py`; [how to run it](../experiments/second_checker/README.md#how-to-run-the-second-checker)
- **Our files:** `experiments/second_checker/second_gap.py`
- **Search, not trusted:** `experiments/second_checker/make_cases.py` (the small trial files)
- **Outside packages:** `numpy`
- **What else:** a trial file; a file `numpy.zip` beside the program; and `g++`, which compiles C++ code that stands in the program. The program is as it came out of a clean room and is not edited; its sha256 is in `experiments/second_checker/second_gap.py.clean.json`. `tests/test_second_gap.py` damages it from outside.
- **Proof:** [SPEC.md, section 4](../experiments/second_checker/SPEC.md#4-theorems-you-may-use), as far as the program uses it, and the arguments at the head of the program, where it has its own replacement for Lemma 7. These are paper arguments; the program evaluates them in verified arithmetic. The second checker is independent of ours in code, libraries and arithmetic; in the mathematics only as far as its author rechecked our proofs.
- **Read by:** written by a model of one family (gpt-6.3-astra, high effort) in a clean room, from SPEC.md and the trial files, without our programs or our numbers; attacked by a model of another family (claude-opus-5-6, medium effort) in a clean room, both on 2 January 2027. The attack found no way to make it print PROVED for a false claim ([its report](../experiments/second_checker/attack_gap.md)). Then us. No person outside the team has read any of it.
- **Assumptions:** printed: numpy and its BLAS use conventional matrix products, `g++` keeps strict binary64 with the options given, the processor rounds to nearest, and the Python interpreter and its standard library are right.
- **Not printed:** that SPEC.md states the model and its theorems correctly where the author did not check them ([not checked](../experiments/second_checker/expected.md#54-not-checked)); that λ₄ < β' is not proved; and that the exit code is 0 for UNKNOWN too.
