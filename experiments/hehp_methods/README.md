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
