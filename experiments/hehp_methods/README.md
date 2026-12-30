# Standard methods against the proven interval for He + H+ → HeH+

Hartree units, fixed nuclei, R = 73/50 bohr. The bare proton has energy 0, so dE = E(HeH+) − E(He).

## Fixed before any energy was computed

- Systems: HeH+ at R = 1.46 bohr; He in its own basis; He with the hydrogen functions at the distance R and no charge there ("He+gH", g for ghost).
- Methods, bases, grids, tolerances and versions: those of [`twoel_methods/compute.py`](../twoel_methods/compute.py), used by import.
  HF, MP2, FCI, SVWN5, PBE, BLYP, B3LYP (with VWN_RPA), PBE0, r2SCAN; cc-pVXZ and aug-cc-pVXZ, X = D, T, Q, 5.
- That makes 3 x 9 x 8 = 216 energies and 72 values of dE for each of the two choices of He. All are reported, failures too.
- Tolerance: 1.6 mHa. "Within" is VERIFIED, REFUTED or UNKNOWN for each printed number.
- A VERIFIED dE counts as "both small" if E(HeH+) and the E(He) used are both VERIFIED, and as "cancels" if one of the two is REFUTED.
- The finer grid is run in aug-cc-pVTZ for all functionals and all three systems.

## Expected, written before the run

The numbers for He are known from the earlier run. Those for HeH+ are guesses from He, from H2 and from the literature value of the HF limit, about −2.9331 Ha (from memory, not looked up).

1. No FCI energy is below the lower bound for HeH+ by more than 1 µHa, and none for He with the ghost functions. If one is, that is the main result.
2. HF: E(HeH+) about 45 mHa too high, dE 3 to 4 mHa too high (binding too weak). REFUTED in the large bases.
3. MP2: E(HeH+) 6 to 8 mHa too high in the largest basis, dE 1 to 2 mHa too high. Which side of 1.6 mHa is open. If within, then by cancellation.
4. FCI: E(HeH+) within 1.6 mHa from X = Q on, not for D or T. dE already within from X = T on. So T would be a cancellation, Q and 5 "both small".
5. SVWN5: E(HeH+) about 70 mHa too high. dE off by a few mHa, sign not predicted.
6. PBE: E(HeH+) about 10 mHa too high; PBE0: about 8 mHa too high. dE off by less than 3 mHa; if within, by cancellation.
7. BLYP: E(HeH+) between −3 and +2 mHa, dE 2 to 4 mHa too high, so possibly a good total energy and a bad difference.
8. B3LYP: E(HeH+) about 9 mHa too low, dE about 2 mHa too high.
9. r2SCAN: E(HeH+) within about 1 mHa, dE about 1 mHa too high. The likeliest functional for "both small".
10. Ghost functions lower E(He) (all methods but MP2 minimise over the basis), so they raise dE. By 1 mHa or less in cc-pVDZ and by less than 0.1 mHa in aug-cc-pV5Z, with few changed verdicts.
11. E(He) in its own basis agrees with the earlier run to 1e-9 Ha, the last printed digit.

## How it came out

Nothing above this line was changed after the first run.

1. Held. The lowest FCI energies end 0.783 mHa (HeH+) and 0.516 mHa (He+gH) above the lower bounds.
2. Held.
3. Held: 6.6 to 6.9 mHa for HeH+, dE 1.0 to 1.3 mHa too high in the largest basis, within the tolerance by cancellation.
4. Held.
5. Held for HeH+ (69 mHa). dE is off by at most 0.505 mHa in the largest basis, less than "a few".
6. Held. PBE and PBE0 give a dE that is too low, by about 1.2 and 0.5 mHa.
7. E(HeH+) is in the range, at −2.4 to −2.1 mHa. dE is only about 1 mHa too high. So it is the difference that is good, not the total energy.
8. Held roughly: 10 mHa too low, and dE 1.3 to 1.6 mHa too high, which our interval cannot decide.
9. Did not hold. E(HeH+) is 1.6 to 1.9 mHa too low, and dE is 0.4 to 0.7 mHa too low, not too high. "Both small" for X = T only.
10. The sign held, also for MP2. The size did not in cc-pVDZ, where it is up to 1.64 mHa. In aug-cc-pV5Z it is at most 0.082 mHa. Five verdicts change.
11. Held: all 72 are equal to the last digit.

## Files

| file | |
|---|---|
| `calculate.py` | the three systems; the calculation itself is `twoel_methods/compute.py`, the only part that needs PySCF |
| `results.json` | versions, settings, inputs, raw and printed energies, finer grid |
| `intervals.json` | the ends as [`hehp_check.py`](../../src/chemcert/twoel/hehp_check.py) prints them |
| `judge.py` | errors and verdicts in fractions, no PySCF |
| `tables.md` | all rows, written by `judge.py` |

The results are discussed in [`notes/hehp-methods.md`](../../notes/hehp-methods.md). PySCF is not a dependency of the project. The command, with pinned
versions, is at the top of `calculate.py`. It took about half an hour with two processes on a busy machine.

    uv run python experiments/hehp_methods/judge.py --checker   # runs the checker (32 s), then writes tables.md
    uv run pytest tests/test_hehp_methods.py                    # recomputes the verdicts on its own

The basis sets are those shipped with PySCF 2.15.1 (PyPI); nothing else was downloaded.

A trial of the tests: with one digit changed in the stored FCI energy of HeH+ in cc-pVQZ (−2.977482985 to −2.976482985, which turns
VERIFIED into REFUTED), six of the 15 tests fail, among them the recomputed verdicts of HeH+ and of both dE columns. We undid the change.
