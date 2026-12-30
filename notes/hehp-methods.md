# Standard methods against the proven energy of He + H⁺ → HeH⁺

Nine standard methods in eight basis sets, computed with PySCF, against the intervals that our checker proves ([proof](hehp-exact.md)): E(HeH⁺) in [−2.979001498, −2.978704196] at R = 73/50 bohr, and dE = E(HeH⁺) − E(He) in [−0.075277393, −0.074944616]. Hartree units, fixed nuclei, 2/R included; the bare proton has energy 0. The claim tested is "within 1.6 mHa" (about 1 kcal/mol): V = VERIFIED, R = REFUTED, U = UNKNOWN. In "dE" helium has its own basis. In "dE, ghost" it also has the hydrogen functions at the distance R, without a charge there.

| | method | cc-pV D T Q 5 | aug-cc-pV D T Q 5 | error in the largest basis (mHa) | basis limit − middle (mHa) [float] |
|---|---|---|---|---|---|
| HeH+ | HF | R R R R | R R R R | [45.668, 45.967] | +45.77 |
| HeH+ | MP2 | R R R R | R R R R | [6.580, 6.878] | +5.87 |
| HeH+ | FCI | R R V V | R R V V | [0.485, 0.783] | +0.03 |
| HeH+ | SVWN5 | R R R R | R R R R | [69.145, 69.443] | +69.24 |
| HeH+ | PBE | R R R R | R R R R | [9.534, 9.832] | +9.63 |
| HeH+ | BLYP | R V R R | R U R R | [-2.400, -2.102] | -2.31 |
| HeH+ | B3LYP | V R R R | V R R R | [-10.105, -9.807] | -10.02 |
| HeH+ | PBE0 | R R R R | R R R R | [7.969, 8.267] | +8.06 |
| HeH+ | r2SCAN | R V U U | R V U U | [-1.890, -1.592] | -1.80 |
| dE | HF | R R R R | R R R R | [3.536, 3.870] | +3.70 |
| dE | MP2 | R V V V | R V V V | [0.981, 1.315] | +1.18 |
| dE | FCI | R V V V | R V V V | [-0.074, 0.260] | +0.12 |
| dE | SVWN5 | U V V V | R V V V | [0.171, 0.505] | +0.32 |
| dE | PBE | V V V V | R V V V | [-1.343, -1.009] | -1.19 |
| dE | BLYP | R V V V | R V V V | [0.853, 1.187] | +1.00 |
| dE | B3LYP | R U U U | R R U U | [1.301, 1.635] | +1.45 |
| dE | PBE0 | U V V V | R V V V | [-0.663, -0.330] | -0.51 |
| dE | r2SCAN | U V V V | R V V V | [-0.747, -0.413] | -0.59 |
| dE, ghost | HF | R R R R | R R R R | [3.539, 3.873] | +3.70 |
| dE, ghost | MP2 | R V V V | R U V V | [1.064, 1.397] | +1.21 |
| dE, ghost | FCI | R V V V | R V V V | [-0.031, 0.302] | +0.12 |
| dE, ghost | SVWN5 | R V V V | R V V V | [0.173, 0.506] | +0.32 |
| dE, ghost | PBE | R V V V | R V V V | [-1.341, -1.008] | -1.19 |
| dE, ghost | BLYP | R V V V | R V V V | [0.855, 1.189] | +1.00 |
| dE, ghost | B3LYP | R U U U | R R U U | [1.302, 1.636] | +1.45 |
| dE, ghost | PBE0 | R V V V | R V V V | [-0.662, -0.328] | -0.51 |
| dE, ghost | r2SCAN | R V V V | R V V V | [-0.745, -0.411] | -0.59 |

**What is proven**, given the assumptions of the checker, is the error interval of each printed number: [E − U, E − L] for an exact value in [L, U]. It is not the error of the method. The basis limit in the last column is an estimate and decides nothing. All 216 energies and 144 values of dE are in [`tables.md`](../experiments/hehp_methods/tables.md); none failed. The nine methods for He alone are in [`two-electron-methods.md`](two-electron-methods.md), and our E(He) equal those in all 72 cases, to every printed digit.

## The three questions

**1. Which numbers are within 1.6 mHa?**

- E(HeH⁺): 9 of 72 are VERIFIED: FCI from X = Q on, r2SCAN for X = T, BLYP/cc-pVTZ, and B3LYP in the two double-zeta sets. 5 are UNKNOWN: r2SCAN from X = Q on and BLYP/aug-cc-pVTZ. 58 are REFUTED.
- dE, He in its own basis: 43 VERIFIED, 21 REFUTED, 8 UNKNOWN. From X = T on, all methods but HF and B3LYP are VERIFIED. HF is REFUTED everywhere. B3LYP is never VERIFIED: its dE is about 1.5 mHa too high, and our interval of 0.33 mHa is too wide to decide.
- dE, He with ghost functions: 41 VERIFIED, 25 REFUTED, 6 UNKNOWN. Five verdicts change: four in cc-pVDZ (SVWN5, PBE, PBE0, r2SCAN), which become REFUTED, and MP2/aug-cc-pVTZ, which becomes UNKNOWN.

**2. Where does a good dE come from?** Of the 43 VERIFIED dE with He in its own basis, 33 have an energy that is itself REFUTED, so they are good because errors cancel. In 6 both energies are VERIFIED. In 4 the verdict on E(HeH⁺) is open. With ghost functions the numbers are 31, 6 and 4.

| within 1.6 mHa for dE | X | E(HeH⁺) and E(He) | errors in aug-cc-pV5Z (mHa): dE | E(HeH⁺) | E(He) |
|---|---|---|---|---|---|
| FCI | Q, 5 | both small | [−0.074, 0.260] | [0.485, 0.783] | [0.523, 0.560] |
| FCI | T | cancel (3.3 to 3.9 and 3.1 to 3.6 mHa) | | | |
| r2SCAN | T | both small | | | |
| r2SCAN | Q, 5 | He small, HeH⁺ open | [−0.747, −0.413] | [−1.890, −1.592] | [−1.180, −1.143] |
| BLYP | T, Q, 5 | cancel | [0.853, 1.187] | [−2.400, −2.102] | [−3.289, −3.253] |
| MP2 | T, Q, 5 | cancel | [0.981, 1.315] | [6.580, 6.878] | [5.562, 5.599] |
| PBE0 | T, Q, 5 | cancel | [−0.663, −0.330] | [7.969, 8.267] | [8.596, 8.633] |
| PBE | T, Q, 5; cc-pVDZ without ghosts | cancel | [−1.343, −1.009] | [9.534, 9.832] | [10.841, 10.877] |
| SVWN5 | T, Q, 5 | cancel | [0.171, 0.505] | [69.145, 69.443] | [68.938, 68.974] |

SVWN5 is the clearest case: both energies are 69 mHa too high and dE is off by at most 0.505 mHa. "Both small" does not exclude that the small errors cancel too: FCI/cc-pVQZ has 1.2 to 1.6 mHa in each energy and at most 0.206 mHa in dE.

**3. Does FCI stay above our lower bound?** Yes, in all eight bases for HeH⁺, and also for He with the ghost functions. The lowest FCI energies end 0.783 mHa and 0.516 mHa above the lower bounds. So this test would only notice a lower bound that is too high by more than that, and it says nothing about the upper bounds. The program and the test allow 1 µHa for the integrals and the convergence, a margin that we chose. **dE has no such test**: it is a difference of two upper bounds, and may fall on either side of the exact value.

## What differed from our expectations

The [list](../experiments/hehp_methods/README.md) was committed before the run and is compared there point by point. These did not come out as written:

- r2SCAN: E(HeH⁺) is 1.6 to 1.9 mHa too low, not within about 1 mHa, and dE is too low, not too high.
- BLYP: we expected dE to be 2 to 4 mHa too high. In the largest basis it is about 1 mHa too high and VERIFIED, while E(HeH⁺) is REFUTED.
- SVWN5: dE is off by at most 0.505 mHa in the largest basis, not by a few mHa.
- B3LYP: dE is 1.3 to 1.6 mHa too high, a little less than the 2 mHa we wrote, and so close to the tolerance that it stays open.
- The ghost functions lower E(He) by up to 1.64 mHa in cc-pVDZ (BLYP), not by at most 1 mHa. In aug-cc-pV5Z it is at most 0.082 mHa (MP2).

## Limits

- One reaction, one distance, one tolerance. This is not the measured proton affinity: no zero-point energy, no motion of the nuclei, no temperature. It is no ranking of functionals.
- The literature value of E(HeH⁺) ([source](hehp-exact.md)) is far sharper, but has no proven error and we did not check it. With it all five open cases of E(HeH⁺) would be outside 1.6 mHa, BLYP/aug-cc-pVTZ by only 0.001 mHa. With that of dE, the five open B3LYP cases (He in its own basis) would be within.
- The [float] limits have no error bound: exponential in X for HF and functionals, X⁻³ for the correlation part of MP2 and FCI. The middle of our interval is not the best guess of the exact value: the literature value of E(HeH⁺) lies 0.146 mHa above it, and the FCI estimate about 0.12 mHa below the literature value.
- The ghost column removes the effect of the hydrogen functions on He only. Both columns still contain the error of a finite basis.
- For 160 functions (aug-cc-pV5Z with H or ghost H) FCI is computed as CCSD, the same for two electrons. Where we ran both they differ by at most 3.1·10⁻¹⁰ Ha.
- A finer grid in aug-cc-pVTZ changes no functional energy by more than 0.0023 µHa. We did not repeat this in other bases.
- We did not check that each self-consistent solution is the lowest one, used no second program, and did not compare PySCF's basis sets with their published source. This affects what a number stands for, not its error interval. "B3LYP" is the variant with VWN_RPA.
- Comparisons with near-exact reference energies are old. Here the reference is an interval with a checked proof.
