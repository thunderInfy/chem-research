# Standard methods against the proven two-electron intervals

The results and their limits are in [`notes/two-electron-methods.md`](../../notes/two-electron-methods.md). Hartree units, fixed nuclei.

## Fixed before any energy was computed

- Systems: H, He, Li+, H2 at R = 1.4 bohr.
- Methods: HF, MP2, FCI, SVWN5, PBE, BLYP, B3LYP (with VWN_RPA, libxc 402), PBE0, r2SCAN. H is spin-polarised.
- Bases: cc-pVXZ and aug-cc-pVXZ, X = D, T, Q, 5, as shipped with PySCF 2.15.1. It has no aug-cc-pV5Z for Li, so those nine rows will say "failed".
- That makes 4 x 9 x 8 = 288 rows. All are reported.
- Tolerance: 1.6 mHa.

## Expected, written before the run

1. No FCI energy is below the lower bound of its interval. If one is, the interval, the calculation or the comparison is wrong, and that is the main result.
2. FCI gets within 1.6 mHa for He and H2 from X = Q on, and not for X = D or T. For Li+ it does not get there in any basis: these sets are made for the valence electron of Li, not for its 1s shell.
3. HF is about 40 mHa too high for all three, MP2 several mHa too high. All REFUTED.
4. SVWN5 is tens of mHa too high. PBE and PBE0 are about 10 mHa too high for He, BLYP and B3LYP a few mHa too low. Some functional may hit one system by accident.
5. D: BLYP and B3LYP are close to 1.6 mHa from the exact D, on which side is open. PBE and PBE0 give a D that is too small, SVWN5 one that is too large, HF one that is about 40 mHa too small.
   E(H) is exact for HF up to the basis, so HF has nothing that could cancel. SVWN5 has large errors in both energies that cancel in part.

## Changed after that list, before any comparison

A first short run was too slow, so we made the grids smaller, (150, 770) to (120, 434) and the finer one (300, 1454) to (200, 974), loosened the gradient tolerance from 1e-7 to 1e-6, and start the functionals from the HF density. Systems, methods, bases and expectations are as written above.

## How it came out

1. Held.
2. Held.
3. HF held. MP2 is REFUTED everywhere, but for Li+ it is 30 mHa too high, more than "several".
4. Held for He with PBE, PBE0 and BLYP. B3LYP is 11 mHa too low for He, more than "a few", and SVWN5 is 137 mHa too high for Li+. The accidental hits are r2SCAN (He, Li+) and BLYP (Li+).
5. The signs held. B3LYP's D is about 1.3 mHa too large in the largest basis, as expected; BLYP's error is at most 0.043 mHa, much smaller than expected.

## Changed after the comparison

2026-12-31: the interval of H2 is now the narrower one from `h2-depth-R1.4.json` (138 functions). Before, it came from `h2-R1.4.json` (78 functions). `results.json` was not touched. Only the rows of H2 and D depend on this interval. One verdict changed: D from FCI/aug-cc-pVTZ, from UNKNOWN to VERIFIED. No row is UNKNOWN now. The numbers in the list above are those with the new interval.

## Files

| file | |
|---|---|
| `compute.py` | the calculation; the only part that needs PySCF |
| `results.json` | versions, settings, inputs, raw and printed energies, failures, finer grid |
| `intervals.json` | the ends as the three checkers in [`src/chemcert/twoel`](../../src/chemcert/twoel) print them |
| `compare.py` | errors and verdicts in fractions, no PySCF |
| `tables.md` | all rows, written by `compare.py` |

PySCF is not a dependency of the project. The command, with pinned versions, is at the top of `compute.py`. It took about 30 minutes with two processes on a busy machine.

    uv run python experiments/twoel_methods/compare.py --checkers   # runs the checkers, then writes tables.md
    uv run pytest tests/test_twoel_methods.py                       # recomputes the verdicts on its own

The basis sets are those shipped with PySCF 2.15.1 (PyPI); nothing else was downloaded.

Tried once: with BLYP/cc-pVQZ for Li+ changed from -7.278353242 to -7.278253242 in `results.json`, which turns VERIFIED into REFUTED, four tests fail.
