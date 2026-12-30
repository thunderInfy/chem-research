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
