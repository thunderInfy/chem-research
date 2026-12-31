# Standard methods against the proven two-electron energies

We computed He, Li⁺ and H₂ (R = 1.4 bohr) with nine standard methods in eight basis sets, and compared each printed energy with the interval that our checkers prove for the exact energy ([helium](two-electron-helium.md), [H₂](h2-exact.md); Hartree units, fixed nuclei). An exact energy in [L, U] and a printed number E give the error interval [E − U, E − L].

**What is proven**, given the assumptions of the checkers, is the error of each printed number. It is not the error of the method or functional: that would need the basis limit, which we only estimate (column [float]). The claim tested is "within 1.6 mHa": V = VERIFIED, R = REFUTED, U = UNKNOWN, – = the calculation failed. D = 2 E(H) − E(H₂), exact value in [0.174473699, 0.174714099] Ha.

**The interval of H₂ used here is the one from the certificate with 78 functions**, `h2-R1.4.json`. Since 2026-12-31 we quote a narrower one, −1.174517191 ≤ E₀ ≤ −1.174475425 Ha ([H₂](h2-exact.md)). It lies inside the old one, so every V and R below stands. The one U, D from FCI/aug-cc-pVTZ, becomes V: its error is then in [−1.527, −1.485] mHa. The tables and the error intervals below were not recomputed.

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
| H2 | HF | R R R R | R R R R | [40.863, 41.104] | +40.92 |
| H2 | MP2 | R R R R | R R R R | [7.122, 7.363] | +6.67 |
| H2 | FCI | R R V V | R R V V | [0.221, 0.463] | +0.02 |
| H2 | SVWN5 | R R R R | R R R R | [37.009, 37.251] | +37.08 |
| H2 | PBE | R R R R | R R R R | [7.799, 8.040] | +7.86 |
| H2 | BLYP | R R R R | R R R R | [4.182, 4.424] | +4.25 |
| H2 | B3LYP | V R R R | V R R R | [-6.216, -5.974] | -6.15 |
| H2 | PBE0 | R R R R | R R R R | [5.431, 5.672] | +5.49 |
| H2 | r2SCAN | R R R R | R R R R | [2.577, 2.818] | +2.64 |
| D | HF | R R R R | R R R R | [-41.094, -40.852] | -40.96 |
| D | MP2 | R R R R | R R R R | [-7.353, -7.112] | -6.71 |
| D | FCI | R R V V | R U V V | [-0.452, -0.211] | -0.06 |
| D | SVWN5 | R R R R | V R R R | [5.419, 5.660] | +5.55 |
| D | PBE | R R R R | R R R R | [-8.010, -7.769] | -7.90 |
| D | BLYP | R V V V | R V V V | [-0.240, 0.002] | -0.11 |
| D | B3LYP | R V V V | R V V V | [1.099, 1.340] | +1.23 |
| D | PBE0 | R R R R | R R R R | [-8.307, -8.065] | -8.18 |
| D | r2SCAN | R R R R | R R R R | [-3.153, -2.912] | -3.03 |

The largest basis is aug-cc-pV5Z, but aug-cc-pVQZ for Li⁺, where aug-cc-pV5Z is missing. All 288 energies and 72 values of D are in [`tables.md`](../experiments/twoel_methods/tables.md).

## The two questions

**Which numbers are within 1.6 mHa?** FCI for He and H₂ from X = Q on; r2SCAN for He from X = T on; r2SCAN for Li⁺ except in cc-pV5Z; BLYP for Li⁺ from X = Q on; B3LYP for H₂ in the two double-zeta sets only. All other energies of these three systems are REFUTED. The intervals leave one case open among all energies and D values: D from FCI/aug-cc-pVTZ, with an error in [−1.724, −1.483] mHa.

**Which D are good, and why?** D is within 1.6 mHa for FCI from X = Q on, for BLYP and B3LYP from X = T on, and for SVWN5 in aug-cc-pVDZ. For FCI, E(H₂) is good as well. For the others E(H₂) is REFUTED, so D is good because errors cancel. The error of D is the sum of the last two columns (mHa):

| | error of D | 2 × error of E(H) | −error of E(H₂) |
|---|---|---|---|
| FCI/aug-cc-pV5Z | [−0.452, −0.211] | 0.010 | [−0.463, −0.221] |
| BLYP/aug-cc-pV5Z | [−0.240, 0.002] | 4.184 | [−4.424, −4.182] |
| B3LYP/aug-cc-pV5Z | [1.099, 1.340] | −4.875 | [5.974, 6.216] |
| SVWN5/aug-cc-pVDZ | [1.121, 1.362] | 43.980 | [−42.859, −42.618] |

For BLYP and B3LYP this holds in all six sets with X ≥ T. For SVWN5 it holds in one set only: in the largest one the error of D is above 5.4 mHa. PBE has almost no error in E(H) (2 × 0.015 mHa), so the error of E(H₂) goes into D nearly unchanged.

## A test of our intervals

FCI is variational, so no FCI energy may lie below our lower bound. None of the 23 does. The program and the test allow 1 µHa for the errors of the integrals and of the convergence in PySCF, a margin that we chose. This test is weak: the FCI energies end 0.46 mHa (H₂), 0.56 mHa (He) and 17.8 mHa (Li⁺) above the lower bounds, so it would only notice a lower bound that is too high by more than that. It says nothing about the upper bounds. BLYP, B3LYP and r2SCAN go below the exact energy in places. That is no contradiction, as these functionals give no upper bound.

## What surprised us

We wrote down what we expected before the run ([list](../experiments/twoel_methods/README.md)). The FCI pattern came out as expected. These did not:

- BLYP's D is much closer than we thought. We expected an error near 1.6 mHa; in the largest basis it is at most 0.24 mHa. The energies behind it are each off by more than 2 mHa.
- B3LYP is 11.4 mHa too low for He. We expected a few mHa.
- SVWN5 is 137 mHa too high for Li⁺, and MP2 is 30 mHa too high. We had expected tens of mHa and "several".
- For Li⁺ in cc-pVQZ, BLYP is VERIFIED and FCI is off by 27 mHa. These sets are made for the valence electron of Li: FCI/cc-pVDZ is even above HF/cc-pV5Z. So for Li⁺ the FCI and MP2 rows measure the basis, and their [float] limit is that of the basis family, not of the method.
- A larger basis can lose a verdict. r2SCAN for Li⁺ goes from VERIFIED to REFUTED in cc-pV5Z ([−1.665, −1.642]). B3LYP/cc-pVDZ has a good E(H₂) and a bad D.

## Limits

- Three systems, one distance, one tolerance. This is no ranking of functionals and says nothing about other molecules. The same comparison for He + H⁺ → HeH⁺ is in [`hehp-methods.md`](hehp-methods.md).
- The [float] limits are estimates without an error bound: exponential in X for HF and functionals, X⁻³ for the correlation part of MP2 and FCI. For He the FCI estimate falls about 0.08 mHa below our proven lower bound, so it is off by at least that much.
- Li has no aug-cc-pV5Z set in PySCF 2.15.1. Those nine rows failed. We did not take the set from elsewhere.
- FCI for H₂ in aug-cc-pV5Z is CCSD, which is the same for two electrons. In the 22 cases where we ran both they differ by at most 3·10⁻¹⁰ Ha.
- A finer grid (200 × 974 instead of 120 × 434 points per atom) in aug-cc-pVTZ changes no functional energy by more than 0.003 µHa. We did not repeat this in other bases.
- We did not check that each self-consistent solution is the lowest one, did not compare with a second program, and did not compare PySCF's basis sets with their published source. This affects what a number stands for, not its error interval.
- "B3LYP" here uses VWN_RPA. Programs differ in this, and the other variant gives other numbers.
- Comparing methods with near-exact two-electron energies is old. What we add here is that the reference is an interval with a checked proof, so the verdicts do not rest on trust in a reference value.
