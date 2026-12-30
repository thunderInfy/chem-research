# Checking a claimed energy of He, Li+ or H2

2026-12-30. Someone states an energy of He, Li+ or H2 with a tolerance, meant as the exact nonrelativistic energy with fixed nuclei. `src/chemcert/molecule_claim.py`
answers VERIFIED, REFUTED or UNKNOWN. It runs our checker on the certificate in the package each time and uses the interval that this run proves, not a stored one. The proofs
are in [two-electron-helium.md](two-electron-helium.md) and [h2-exact.md](h2-exact.md). For crystals there is [another command](energy-claims.md).

| system | total energy, Ha | half the width, mHa |
|---|---|---|
| He | [−2.903759580, −2.903724105] | 0.0177375 |
| Li+ | [−7.279935371, −7.279913170] | 0.0111005 |
| H2 at R = 7/5 bohr | [−1.174714099, −1.174473699] | 0.1202 |

## The claim file

JSON. Every field is required, except that `R_bohr` is for H2 only. A field that is unknown or given twice is an error. No default is filled in.

| field | value |
|---|---|
| `system` | `He`, `Li+` or `H2` |
| `R_bohr` | H2 only: the distance of the protons in bohr, in quotes. It must equal 7/5 exactly: `1.4` and `7/5` do, `1.4011` does not |
| `quantity` | `total energy`, which for H2 includes the repulsion 1/R of the protons; or `binding energy at this R`, for H2 only |
| `energy`, `tolerance` | decimals in quotes, the tolerance not negative; the form is that of [energy-claims.md](energy-claims.md#4-the-claim-file) |
| `unit` | `Ha`, `Ry` or `eV`, for both |
| `model` | exactly `exact nonrelativistic energy, fixed point nuclei` |

The binding energy at R is D = 2 E(H) − E, where E is the total energy of H2 at R and E(H) = −1/2 Ha exactly in this model. It is positive if the molecule lies below two separate atoms. From L ≤ E ≤ U follows
−1 − U ≤ D ≤ −1 − L, so D is in [0.174473699, 0.174714099] Ha.

Another system, another distance, a length in angstrom (`R_angstrom`) or another model text is "a different model" and gets no verdict. So do D_e and D_0. D_e belongs to the minimum of the energy
curve, which is not exactly at 7/5 bohr, and D_0 also needs the zero-point energy.

## Example

`claim.json`:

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
proven in this run: [-1.174714099, -1.174473699] Ha for the total energy
  binding energy D = 2 E(H) - E, with E(H) = -1/2 Ha exactly in this model; positive if the molecule is bound at this R
  so D is in [0.174473699, 0.174714099] Ha: its lower end comes from the upper end of E
  1 Ha = 27.211386245981 eV (CODATA 2022, NIST), taken as exact by convention
our interval for the claimed energy: [4.7476712132, 4.7542128306] eV
the claimed range: [4.7377000000, 4.7577000000] eV

VERIFIED
The exact energy of the stated model is within the tolerance of this number.

assumptions:
  - two electrons, two protons as fixed points, Coulomb forces, no relativity, no radiation
  - the proofs in notes/h2-exact.md and notes/h2plus-exact.md
  - src/chemcert/twoel/h2_check.py and h2plus_check.py, molecule_claim.py, claim.py, outward.py and source.py, Python and python-flint (FLINT) are correct
certificate, read and checked in this run: src/chemcert/twoel/certificates/h2-R1.4.json
  sha256 69523a7c92ec8d16b9c58c299682916509e6330d234f752cf88ecd3f10049f94
```

On one core of a shared machine this took 6.8 s. A claim about He or Li+ took 0.2 s.

## The verdict

I is our closed interval in the quantity and unit of the claim, and C = [energy − tolerance, energy + tolerance]. They are compared as fractions. Only the printed decimals are rounded, always outward.
1 Ha = 27.211386245981 eV is taken as exact by convention.

- **VERIFIED**: I lies in C; common ends are allowed. The exact energy of the model is within the tolerance of the number.
- **REFUTED**: I and C have no point in common. The exact energy is not within the tolerance. If the number comes from an approximate method or a finite basis, this only says that its error exceeds the
  tolerance. It says nothing about a bug in a program.
- **UNKNOWN**: anything else, also if I and C only touch. If the tolerance is below half the width of I, VERIFIED is impossible, and the report says so.

After REFUTED the report may list a change with which the claim would be VERIFIED: another unit, or for H2 an energy without 1/R (5/7 Ha less). These hints are not part of the verdict.

The exit code is 0 for a verdict, 2 for a claim that cannot be used or is about a different model, and 3 if our side is broken. A certificate that is missing, refused, about another system or without an
interval gives 3, never UNKNOWN.

## Published values, for comparison only

These come from other people's calculations, without a proven error. The program does not use them. Each lies inside our interval.

| system | energy, Ha | source |
|---|---|---|
| He | −2.90372437703411959831… | V. I. Korobov, [arXiv:physics/0204079v2](https://arxiv.org/abs/physics/0204079v2) (2002), read in December 2026 |
| Li+ | −7.27991341266931 | table 1 of [arXiv:2608.10695v1](https://arxiv.org/abs/2608.10695v1) (2026), as in [two-electron-helium.md](two-electron-helium.md) |
| H2, R = 1.4 bohr | −1.174475714220(1) | J. S. Sims and S. A. Hagstrom, J. Chem. Phys. 124, 094101 (2006), read in the [copy at NIST](https://www.nist.gov/system/files/documents/2017/05/09/sims-h2.pdf) in December 2026 |

All three lie near the upper end of our interval. With a tolerance of 1e-6 Ha each gives UNKNOWN: our intervals are too wide for the precision of these calculations.

## Limits

- An error smaller than our interval can pass. For H2 that is up to about 0.24 mHa, or 6.5 meV.
- The energies are those of a model. The measured energies differ, because nuclei move and because of relativity.
- H2 at one distance only. So there is no equilibrium distance, no vibration, no reaction energy.
- The verdict rests on the assumptions that the report prints. No proof assistant has checked the proofs, and no person outside the team has refereed them.
