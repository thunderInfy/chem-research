# Standard methods against the proven two-electron energies

We computed He, Li⁺ and H₂ (R = 1.4 bohr) with nine standard methods in eight basis sets, and compared each printed energy with the interval that our checkers prove for the exact energy ([helium](two-electron-helium.md), [H₂](h2-exact.md); Hartree units, fixed nuclei). An exact energy in [L, U] and a printed number E give the error interval [E − U, E − L].

**What is proven**, given the assumptions of the checkers, is the error of each printed number. It is not the error of the method or functional: that would need the basis limit, which we only estimate (column [float]). The claim tested is "within 1.6 mHa": V = VERIFIED, R = REFUTED, U = UNKNOWN, – = the calculation failed. D = 2 E(H) − E(H₂), exact value in [0.174475425, 0.174517191] Ha.

**The interval of H₂** is −1.174517191 ≤ E₀ ≤ −1.174475425 Ha, from the certificate with 138 functions, `h2-depth-R1.4.json`. Until 2026-12-31 this note used the wider interval [−1.174714099, −1.174473699] Ha of an earlier certificate. The computed energies are the same as before. One verdict changed: D from FCI/aug-cc-pVTZ was UNKNOWN and is now VERIFIED.

| | method | cc-pV D T Q 5 | aug-cc-pV D T Q 5 | error in the largest basis (mHa) | basis limit − middle (mHa) [float] |
|---|---|---|---|---|---|
| He | HF | R R R R | R R R R | [42.097, 42.133] | +42.07 |
| He | MP2 | R R R R | R R R R | [5.562, 5.599] | +4.68 |
| He | FCI | R R V V | R R V V | [0.523, 0.560] | -0.10 |
| He | SVWN5 | R R R R | R R R R | [68.938, 68.974] | +68.92 |
| He | PBE | R R R R | R R R R | [10.841, 10.877] | +10.82 |
| He | BLYP | R R R R | R R R R | [-3.289, -3.253] | -3.31 |
| He | B3LYP | R R R R | R R R R | [-11.442, -11.405] | -11.47 |
| He | PBE0 | R R R R | R R R R | [8.596, 8.633] | +8.57 |
| He | r2SCAN | R V V V | R V V V | [-1.180, -1.143] | -1.21 |
| Li+ | HF | R R R R | R R R – | [43.528, 43.551] | +43.54 |
| Li+ | MP2 | R R R R | R R R – | [29.588, 29.612] | +27.41 |
| Li+ | FCI | R R R R | R R R – | [27.339, 27.362] | +25.05 |
| Li+ | SVWN5 | R R R R | R R R – | [137.518, 137.541] | +137.52 |
| Li+ | PBE | R R R R | R R R – | [23.960, 23.983] | +23.80 |
| Li+ | BLYP | R R V V | R R V – | [1.542, 1.565] | +0.86 |
| Li+ | B3LYP | R R R R | R R R – | [-5.605, -5.582] | -5.69 |
| Li+ | PBE0 | R R R R | R R R – | [17.824, 17.847] | +17.81 |
| Li+ | r2SCAN | V V V R | V V V – | [-1.403, -1.380] | -1.40 |
| H2 | HF | R R R R | R R R R | [40.864, 40.907] | +40.82 |
| H2 | MP2 | R R R R | R R R R | [7.124, 7.166] | +6.57 |
| H2 | FCI | R R V V | R R V V | [0.223, 0.266] | -0.08 |
| H2 | SVWN5 | R R R R | R R R R | [37.011, 37.054] | +36.98 |
| H2 | PBE | R R R R | R R R R | [7.801, 7.844] | +7.76 |
| H2 | BLYP | R R R R | R R R R | [4.184, 4.227] | +4.15 |
| H2 | B3LYP | V R R R | V R R R | [-6.214, -6.171] | -6.25 |
| H2 | PBE0 | R R R R | R R R R | [5.432, 5.475] | +5.39 |
| H2 | r2SCAN | R R R R | R R R R | [2.579, 2.621] | +2.54 |
| D | HF | R R R R | R R R R | [-40.897, -40.854] | -40.87 |
| D | MP2 | R R R R | R R R R | [-7.156, -7.113] | -6.61 |
| D | FCI | R R V V | R V V V | [-0.255, -0.213] | +0.03 |
| D | SVWN5 | R R R R | V R R R | [5.616, 5.658] | +5.64 |
| D | PBE | R R R R | R R R R | [-7.813, -7.770] | -7.80 |
| D | BLYP | R V V V | R V V V | [-0.043, 0.000] | -0.01 |
| D | B3LYP | R V V V | R V V V | [1.296, 1.339] | +1.33 |
| D | PBE0 | R R R R | R R R R | [-8.110, -8.067] | -8.09 |
| D | r2SCAN | R R R R | R R R R | [-2.956, -2.913] | -2.93 |

The largest basis is aug-cc-pV5Z, but aug-cc-pVQZ for Li⁺, where aug-cc-pV5Z is missing. All 288 rows for energies and 72 values of D are in [`tables.md`](../experiments/twoel_methods/tables.md).

| | VERIFIED | REFUTED | UNKNOWN | failed |
|---|---|---|---|---|
| He | 10 | 62 | 0 | 0 |
| Li+ | 9 | 54 | 0 | 9 |
| H2 | 6 | 66 | 0 | 0 |
| D | 18 | 54 | 0 | 0 |

## The two questions

**Which numbers are within 1.6 mHa?** FCI for He and H₂ from X = Q on; r2SCAN for He from X = T on; r2SCAN for Li⁺ except in cc-pV5Z; BLYP for Li⁺ from X = Q on; B3LYP for H₂ in the two double-zeta sets only. All other energies of these three systems are REFUTED. The intervals leave no case open, neither among these energies nor among the values of D. The closest call for D is FCI/aug-cc-pVTZ, with an error in [−1.527, −1.485] mHa.

**Which D are good, and why?** D is within 1.6 mHa for FCI from X = Q on and in aug-cc-pVTZ, for BLYP and B3LYP from X = T on, and for SVWN5 in aug-cc-pVDZ. For FCI from X = Q on, E(H₂) is good as well. In the other 14 cases E(H₂) is REFUTED, so D is good because errors cancel. The error of D is the sum of the last two columns (mHa):

| | error of D | 2 × error of E(H) | −error of E(H₂) |
|---|---|---|---|
| FCI/aug-cc-pV5Z | [−0.255, −0.213] | 0.010 | [−0.266, −0.223] |
| FCI/aug-cc-pVTZ | [−1.527, −1.485] | 0.358 | [−1.885, −1.842] |
| BLYP/aug-cc-pV5Z | [−0.043, 0.000] | 4.184 | [−4.227, −4.184] |
| B3LYP/aug-cc-pV5Z | [1.296, 1.339] | −4.875 | [6.171, 6.214] |
| SVWN5/aug-cc-pVDZ | [1.318, 1.361] | 43.980 | [−42.662, −42.619] |

For BLYP and B3LYP this holds in all six sets with X ≥ T. For SVWN5 it holds in one set only: in the largest one the error of D is above 5.6 mHa. For FCI it holds in aug-cc-pVTZ only: the hydrogen atom takes 0.358 mHa off an error of 1.84 to 1.89 mHa. In cc-pVTZ the error of D is still at least 1.760 mHa in size. PBE has almost no error in E(H) (2 × 0.015 mHa), so the error of E(H₂) goes into D nearly unchanged.

## A test of our intervals

FCI is variational, so no FCI energy may lie below our lower bound. None of the 23 does. The program and the test allow 1 µHa for the errors of the integrals and of the convergence in PySCF, a margin that we chose. This test is weak: the FCI energies end 0.27 mHa (H₂), 0.56 mHa (He) and 17.8 mHa (Li⁺) above the lower bounds, so it would only notice a lower bound that is too high by more than that. It says nothing about the upper bounds. BLYP, B3LYP and r2SCAN go below the exact energy in places. That is no contradiction, as these functionals give no upper bound.

## What surprised us

We wrote down what we expected before the run ([list](../experiments/twoel_methods/README.md)). The FCI pattern came out as expected. These did not:

- BLYP's D is much closer than we thought. We expected an error near 1.6 mHa; in the largest basis it is at most 0.043 mHa. The energies behind it are each off by more than 2 mHa.
- B3LYP is 11.4 mHa too low for He. We expected a few mHa.
- SVWN5 is 137 mHa too high for Li⁺, and MP2 is 30 mHa too high. We had expected tens of mHa and "several".
- For Li⁺ in cc-pVQZ, BLYP is VERIFIED and FCI is off by 27 mHa. These sets are made for the valence electron of Li: FCI/cc-pVDZ is even above HF/cc-pV5Z. So for Li⁺ the FCI and MP2 rows measure the basis, and their [float] limit is that of the basis family, not of the method.
- A larger basis can lose a verdict. r2SCAN for Li⁺ goes from VERIFIED to REFUTED in cc-pV5Z ([−1.665, −1.642]). B3LYP/cc-pVDZ has a good E(H₂) and a bad D.

## Limits

- Three systems, one distance, one tolerance. This is no ranking of functionals and says nothing about other molecules. The same comparison for He + H⁺ → HeH⁺ is in [`hehp-methods.md`](hehp-methods.md).
- The [float] limits are estimates without an error bound: exponential in X for HF and functionals, X⁻³ for the correlation part of MP2 and FCI. The FCI estimate in the table falls below our proven lower bound, by about 0.08 mHa for He and 0.06 mHa for H₂, so it is off by at least that much.
- Li has no aug-cc-pV5Z set in PySCF 2.15.1. Those nine rows failed. We did not take the set from elsewhere.
- FCI for H₂ in aug-cc-pV5Z is CCSD, which is the same for two electrons. In the 22 cases where we ran both they differ by at most 3·10⁻¹⁰ Ha.
- A finer grid (200 × 974 instead of 120 × 434 points per atom) in aug-cc-pVTZ changes no functional energy by more than 0.003 µHa. We did not repeat this in other bases.
- We did not check that each self-consistent solution is the lowest one, did not compare with a second program, and did not compare PySCF's basis sets with their published source. This affects what a number stands for, not its error interval.
- "B3LYP" here uses VWN_RPA. Programs differ in this, and the other variant gives other numbers.
- Comparing methods with near-exact two-electron energies is old. What we add here is that the reference is an interval with a checked proof, so the verdicts do not rest on trust in a reference value.
