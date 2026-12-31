# Checking a claimed energy of He, Li+, H2 or HeH+

2026-12-30. Someone states an energy of He, Li+, H2 or HeH+, or of the reaction He + H+ -> HeH+, with a tolerance, meant as the exact nonrelativistic energy with fixed nuclei. `src/chemcert/molecule_claim.py`
answers VERIFIED, REFUTED or UNKNOWN. It runs our checker on the certificate in the package each time and uses the interval that this run proves, not a stored one. The proofs
are in [two-electron-helium.md](two-electron-helium.md), [h2-exact.md](h2-exact.md) and [hehp-exact.md](hehp-exact.md). For crystals there is [another command](energy-claims.md).

2026-12-31. For H2 the program now reads the certificate `h2-depth-R1.4.json` (138 functions). Before, it read `h2-R1.4.json` (78 functions), with the interval [−1.174714099, −1.174473699] Ha. The new interval lies
inside the old one, so VERIFIED and REFUTED stay as they were. Some claims that got UNKNOWN are now decided. For example, a total energy of −1.1745 ± 0.0001 Ha is VERIFIED, and −1.1746 ± 0.00005 Ha is REFUTED.

| system | total energy, Ha | half the width, mHa |
|---|---|---|
| He | [−2.903759580, −2.903724105] | 0.0177375 |
| Li+ | [−7.279935371, −7.279913170] | 0.0111005 |
| H2 at R = 7/5 bohr | [−1.174517191, −1.174475425] | 0.020883 |
| HeH+ at R = 73/50 bohr | [−2.979001498, −2.978704196] | 0.148651 |

## The claim file

JSON. Every field is required, except that `R_bohr` is for H2 and HeH+ only. A field that is unknown or given twice is an error. No default is filled in.

| field | value |
|---|---|
| `system` | `He`, `Li+`, `H2` or `HeH+` |
| `R_bohr` | H2 and HeH+ only: the distance of the nuclei in bohr, in quotes. It must equal 7/5 for H2 and 73/50 for HeH+ exactly: for H2 `1.4` and `7/5` do, `1.4011` does not; for HeH+ `1.46` and `73/50` do |
| `quantity` | `total energy`, which includes the repulsion of the nuclei, 1/R for H2 and 2/R for HeH+; or `binding energy at this R`, for H2 only; or `reaction energy He + H+ -> HeH+ at this R`, for HeH+ only |
| `energy`, `tolerance` | decimals in quotes, the tolerance not negative; the form is that of [energy-claims.md](energy-claims.md#4-the-claim-file) |
| `unit` | `Ha`, `Ry` or `eV`, for both |
| `model` | exactly `exact nonrelativistic energy, fixed point nuclei` |

The binding energy at R is D = 2 E(H) − E, where E is the total energy of H2 at R and E(H) = −1/2 Ha exactly in this model. It is positive if the molecule lies below two separate atoms. From L ≤ E ≤ U follows
−1 − U ≤ D ≤ −1 − L, so D is in [0.174475425, 0.174517191] Ha.

The reaction energy at R is E(HeH+) − E(He), where E(HeH+) is the total energy at R. The bare proton has energy 0 in this model. It is negative if the molecule is lower than the helium atom and a
distant proton. The run proves both energies, each from its own certificate. The lower end is that of HeH+ minus the upper end of He, and the upper end is that of HeH+ minus the lower end of He. This gives
[−0.075277393, −0.074944616] Ha, with half the width 0.1663885 mHa. It holds at one distance, with the nuclei at rest. It is not the measured proton affinity of helium.

Another system, another distance, a length in angstrom (`R_angstrom`) or another model text is "a different model" and gets no verdict. So do these quantities, each with its reason:

- D_e and D_0. D_e belongs to the minimum of the energy curve. For H2 this is not exactly at 7/5 bohr, and for HeH+ we have not shown that it is at 73/50 bohr. D_0 also needs the zero-point energy.
- for HeH+, `proton affinity` and `PA`. This needs the zero-point energy, the temperature and moving nuclei. Its usual sign is also the opposite of that of our reaction energy.
- for HeH+, `binding energy at this R`. Use the reaction energy, and mind the sign.

## Example

For the binding energy of H2, `claim.json`:

```json
{
  "system": "H2", "R_bohr": "1.4",
  "quantity": "binding energy at this R",
  "energy": "4.7477", "tolerance": "0.01", "unit": "eV",
  "model": "exact nonrelativistic energy, fixed point nuclei"
}
```

`uv run python -m chemcert.molecule_claim claim.json` prints

```
claim file 'claim.json', sha256 985fcd3ef15aff858801146c1ec6ffa6bb9c6c40a9d52d5ea25d7c466f1d6696
claim: the binding energy at this R of H2 is 4.7477 +- 0.01 eV
model: exact nonrelativistic energy, fixed point nuclei; two electrons, two protons at the distance R = 7/5 bohr
  the total energy includes the repulsion 1/R of the protons
proven in this run: [-1.174517191, -1.174475425] Ha for the total energy
  binding energy D = 2 E(H) - E, with E(H) = -1/2 Ha exactly in this model; positive if the molecule is bound at this R
  so D is in [0.174475425, 0.174517191] Ha: its lower end comes from the upper end of E
  1 Ha = 27.211386245981 eV (CODATA 2022, NIST), taken as exact by convention
our interval for the claimed energy: [4.7477181801, 4.7488546909] eV
the claimed range: [4.7377000000, 4.7577000000] eV

VERIFIED
The exact energy of the stated model is within the tolerance of this number.

assumptions:
  - two electrons, two protons as fixed points, Coulomb forces, no relativity, no radiation
  - the proofs in notes/h2-exact.md and notes/h2plus-exact.md
  - src/chemcert/twoel/h2_check.py and h2plus_check.py, molecule_claim.py, claim.py, outward.py and source.py, Python and python-flint (FLINT) are correct
certificate, read and checked in this run: src/chemcert/twoel/certificates/h2-depth-R1.4.json
  sha256 a3510693bf8f2649eea5e2928a0b43703ed5066e162eda75d41f937d7cdecca9
```

On one core of a shared machine this took 18 s. A claim about He or Li+ took 0.2 s.

For the reaction, `claim.json`:

```json
{
  "system": "HeH+", "R_bohr": "1.46",
  "quantity": "reaction energy He + H+ -> HeH+ at this R",
  "energy": "-0.07498", "tolerance": "0.0004", "unit": "Ha",
  "model": "exact nonrelativistic energy, fixed point nuclei"
}
```

gives

```
claim file 'claim.json', sha256 4bcd76dfbb83520a59d6d5adf3810d52731cdb26c9cbb2324d0477c40cdde345
claim: the reaction energy He + H+ -> HeH+ at this R is -0.07498 +- 0.0004 Ha
model: exact nonrelativistic energy, fixed point nuclei; two electrons, two nuclei of charges 2 and 1 at the distance R = 73/50 bohr
  the total energy includes the repulsion 2/R of the nuclei
proven in this run: [-2.979001498, -2.978704196] Ha for the total energy of HeH+
  and [-2.903759580, -2.903724105] Ha for the total energy of He
  reaction energy E(HeH+) - E(He); the bare proton has energy 0 in this model; negative if the molecule is lower
  so it is in [-0.075277393, -0.074944616] Ha: lower end of HeH+ minus upper end of He, upper end of HeH+ minus lower end of He
  this is for one distance and nuclei at rest, without zero-point energy; it is not the measured proton affinity
our interval for the claimed energy: [-0.0752773930, -0.0749446160] Ha
the claimed range: [-0.0753800000, -0.0745800000] Ha

VERIFIED
The exact energy of the stated model is within the tolerance of this number.

assumptions:
  - two electrons, nuclei as fixed points (charges 2 and 1 in HeH+, 2 in He), Coulomb forces, no relativity, no radiation
  - the proofs in notes/hehp-exact.md, notes/h2-exact.md, notes/heh2plus-exact.md and notes/two-electron-helium.md
  - src/chemcert/twoel/hehp_check.py, h2_check.py, heh2plus_check.py, h2plus_check.py and he_check.py, molecule_claim.py, claim.py, outward.py and source.py, Python and python-flint (FLINT) are correct
certificate, read and checked in this run: src/chemcert/twoel/certificates/hehp-R1.46.json
  sha256 82c6fed7a77a3e4dd49b02e5a79f788be3227f8af3634930afbbc5f68165df87
certificate, read and checked in this run: src/chemcert/twoel/certificates/he-2.json
  sha256 d6518a67f28d7671e44eea5cd3aa0893f8f9c27497db1892949667940d9e9f6c
```

This took 33 s of processor time and 57 s on the clock, on a shared machine that was busy. A claim about the total energy of HeH+ took 39 s and 77 s. It does not read the certificate for helium.

## The verdict

I is our closed interval in the quantity and unit of the claim, and C = [energy − tolerance, energy + tolerance]. They are compared as fractions. Only the printed decimals are rounded, always outward.
1 Ha = 27.211386245981 eV is taken as exact by convention.

- **VERIFIED**: I lies in C; common ends are allowed. The exact energy of the model is within the tolerance of the number.
- **REFUTED**: I and C have no point in common. The exact energy is not within the tolerance. If the number comes from an approximate method or a finite basis, this only says that its error exceeds the
  tolerance. It says nothing about a bug in a program.
- **UNKNOWN**: anything else, also if I and C only touch. If the tolerance is below half the width of I, VERIFIED is impossible, and the report says so.

After REFUTED the report may list a change with which the claim would be VERIFIED: another unit; for a total energy of H2 or HeH+ the energy without the repulsion of the nuclei (5/7 or 100/73 Ha less); for the reaction the
opposite sign. Each is tried alone. These hints are not part of the verdict.

The exit code is 0 for a verdict, 2 for a claim that cannot be used or is about a different model, and 3 if our side is broken. A certificate that is missing, refused, about another system or without an
interval gives 3, never UNKNOWN. For the reaction this holds for each of its two certificates.

## Published values, for comparison only

These come from other people's calculations, without a proven error. The program does not use them. Each lies inside our interval.

| system | energy, Ha | source |
|---|---|---|
| He | −2.90372437703411959831… | V. I. Korobov, [arXiv:physics/0204079v2](https://arxiv.org/abs/physics/0204079v2) (2002), read in December 2026 |
| Li+ | −7.27991341266931 | table 1 of [arXiv:2608.10695v1](https://arxiv.org/abs/2608.10695v1) (2026), as in [two-electron-helium.md](two-electron-helium.md) |
| H2, R = 1.4 bohr | −1.174475714220(1) | J. S. Sims and S. A. Hagstrom, J. Chem. Phys. 124, 094101 (2006), read in the [copy at NIST](https://www.nist.gov/system/files/documents/2017/05/09/sims-h2.pdf) in December 2026 |
| HeH+, R = 1.46 bohr | −2.978706600342 | K. Pachucki, [arXiv:1203.3927v1](https://arxiv.org/abs/1203.3927v1) (2012), table II, as in [hehp-exact.md](hehp-exact.md): the next row plus the energy of He |
| He + H+ -> HeH+, R = 1.46 bohr | −0.074982223308(1) | the same table |

The four total energies lie near the upper end of our interval. The reaction energy lies 0.04 mHa below its upper end. With a tolerance of 1e-6 Ha each of the five gives UNKNOWN: our intervals are too wide for the precision of these calculations.

## Limits

- An error smaller than our interval can pass. For H2 that is up to about 0.042 mHa, or 1.14 meV; for HeH+ 0.30 mHa, or 8.1 meV; for the reaction 0.33 mHa, or 9.1 meV.
- The energies are those of a model. The measured energies differ, because nuclei move and because of relativity.
- H2 and HeH+ at one distance each. So there is no equilibrium distance, no vibration, no proton affinity. The only reaction is He + H+ -> HeH+ at R = 73/50 bohr.
- The verdict rests on the assumptions that the report prints. No proof assistant has checked the proofs, and no person outside the team has refereed them.
