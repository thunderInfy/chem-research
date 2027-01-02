Number: 350

| [Second checker: energy of an argon or diamond crystal model under an assumption about the gap](#second-checker-energy-of-an-argon-or-diamond-crystal-model-under-an-assumption-about-the-gap) | interval under an assumption | `second_checker/second_energy.py` |

### Second checker: energy of an argon or diamond crystal model under an assumption about the gap

A model of another family has read this; no person outside the team has.

- **Names in the code:** none; the program is the kind.
- **Meaning:** The infimum E of the electronic energy per primitive cell lies in the printed interval, in Ry, **if the claim GAP of the block above holds for the same file and the same β', which this program ASSUMES**; it says so in the output. The models and E are those of the blocks for `gaproute_bands/energy.py` (argon) and `diamond_energy/energy.py` (diamond): reduced Hartree–Fock WITHOUT exchange and without correlation. The exact statement is the claim ENERGY in [SPEC.md, section 2](../experiments/second_checker/SPEC.md#23-energy).
- **Answer:** PROVED IF GAP with an interval, its ends as exact fractions and as decimals rounded outwards; or UNKNOWN with the reason. Our runs on two small trial files, with β' and ν as in our own records: −63.2033199 ≤ E ≤ −4.7312643 for argon and −320.2047258 ≤ E ≤ 10.8823886 for diamond (decimals rounded outwards). Both overlap with the intervals of our own programs, which says little because they are so wide; [the comparison of the parts](../experiments/second_checker/expected.md#6-the-second-checker-of-energy) says more. It never says that a stated energy is wrong.
- **What it does not say:** Nothing about real argon or diamond. It does not prove GAP; `second_gap.py` does that, and so do our own gap programs, for the same file and β'. E is not the total energy: the ion-ion (Ewald) energy and the finite G = 0 constant of the local pseudopotential are left out. It has run on the small files only, so our narrow intervals for argon and diamond have not been repeated with it.
- **Program:** `experiments/second_checker/second_energy.py`; [how to run it](../experiments/second_checker/README.md#how-to-run-the-second-checker)
- **Our files:** `experiments/second_checker/second_energy.py`
- **Search, not trusted:** `experiments/second_checker/make_cases.py` (the small trial files)
- **Outside packages:** none
- **What else:** a trial file. The program is as it came out of a clean room and is not edited; its sha256 is in `experiments/second_checker/second_energy.py.clean.json`. Its own tests do not reach the formula of the two ends, so a passing `--tests-only` says nothing about them; `tests/test_second_energy.py` does reach it, by damaging the program from outside.
- **Proof:** [SPEC.md, sections 4.1 to 4.3, 4.5, 4.9 to 4.12, 4.14 and 4.15](../experiments/second_checker/SPEC.md#4-theorems-you-may-use), and the arguments in the head of the program, which it prints as PROOF MAP. These are paper arguments; the program evaluates them in exact integers and fractions. The second checker is independent of ours in code, libraries and arithmetic; in the mathematics only as far as its author rechecked our proofs.
- **Read by:** written by a model of one family (gpt-6.3-astra, high effort) in a clean room, from SPEC.md and two trial files, without our programs or our numbers; attacked by a model of another family (claude-opus-5-6, medium effort) in a clean room, both on 2 January 2027. The attack derived every step again and found no way to make it print a false PROVED IF GAP ([its report](../experiments/second_checker/attack_energy.md)). Then us. No person outside the team has read any of it.
- **Assumptions:** printed: GAP for this file and this β'; the integers, fractions, hashes and unpacking of ordinary CPython; the hardware and the operating system.
- **Not printed:** which program proves GAP, and that the word PROVED never stands alone: a line that only contains `PROVED IF GAP` is not enough, because an UNKNOWN line can quote text from the input file. Take the whole line and exit code 0.
