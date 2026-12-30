# Thermo data of GRI-Mech 3.0 and h2o2: continuity at Tmid and bounds on cp

2026-12-27. Made with `chemcert` (what each claim means: [claims.md](claims.md); how to run it: the [README](../README.md#run-it)). All certificates
behind the first table were accepted by the checker: 266 for GRI-Mech 3.0 and 46 for h2o2.

## Results

Assuming rounding to nearest, with zeros printed as `0.00000000E+00` exact:

| Claim | GRI-Mech 3.0 (53 species) | h2o2 (9 species) |
|---|---|---|
| compatible with continuity | 33 VERIFIED, 20 REFUTED | 9 VERIFIED |
| cp/R > 0 on the whole range | 53 VERIFIED | 9 VERIFIED |
| cp/R >= 5/2 as printed | 51 VERIFIED, 2 REFUTED (H, N) | 8 VERIFIED, 1 REFUTED (H) |
| compatible with cp/R >= 5/2 | 52 VERIFIED, 1 REFUTED (N) | 9 VERIFIED |
| jump of g/RT of greatest magnitude, with its sign | 5.51e-6 (C3H8) | 9.28e-8 (H2O2) |
| jump of ln Kc of greatest magnitude, with its sign | -7.26e-6 (HO2+C3H7<=>O2+C3H8) | 1.69e-7 (H+H2O2<=>OH+H2O) |

"Compatible" means that some coefficients that round to the printed digits have the property, not that the printed
polynomial has it. There were no UNKNOWN verdicts. Jumps are the value just above Tmid minus the value just below,
with the printed coefficients. The checker verifies an interval for each single jump. Which jump is the greatest is read off
the verified intervals by the search; the checker does not rank them.

At Tmid both polynomials of a species are tested: a claim about cp on the whole range covers the low polynomial on
[Tlow, Tmid] and the high one on [Tmid, Thigh], with both ends. A value at Tmid that only one of the two has counts.

**Continuity.** For 20 species of GRI-Mech 3.0, no coefficients that round to the printed digits make cp, h and s all
continuous at Tmid. "Box" is how many times wider the rounding intervals would have to be; it is informational and the
checker does not verify it.

| Species | Box | g/RT jump | | Species | Box | g/RT jump |
|---|---|---|---|---|---|---|
| HOCN | 1140 | 3.93e-8 | | N2 | 4.02 | -2.43e-6 |
| HNCO | 276 | -5.00e-8 | | NCO | 2.36 | 1.84e-7 |
| HCNO | 208 | 2.97e-8 | | NH | 2.30 | 1.23e-6 |
| C3H7 | 54.3 | -1.72e-6 | | N2O | 2.01 | 1.05e-7 |
| C3H8 | 51.8 | 5.51e-6 | | NO2 | 1.68 | -1.07e-6 |
| HCCOH | 21.9 | 6.05e-7 | | NH3 | 1.47 | -2.88e-7 |
| HCCO | 16.1 | 2.90e-6 | | HNO | 1.19 | 1.63e-6 |
| CH2CHO | 12.3 | -5.45e-6 | | CN | 1.07 | 2.22e-7 |
| H2CN | 10.8 | 5.26e-6 | | N | 1.04 | -1.22e-6 |
| CH3O | 10.2 | 2.07e-6 | | HCNN | 4.21 | 8.98e-7 |

- A small g/RT jump does not imply consistency. HOCN, HNCO and HCNO have the smallest g/RT jumps in this table, but
  their cp/R jumps are about 1e-5 to 4e-5, far more than rounding allows.
- We do not say that any of these jumps matters in a simulation. That needs a limit from the user.
- ln Kc was computed for the 309 of 325 reactions that are reversible and have no `REV` rate (28 of 28 in h2o2).
- A jump of ln Kc at t is claimed only if every net participant is a gas with thermo data on both sides of t
  (Tlow < t < Thigh). A reaction with a photon (`HV` that is not declared as a species) has no thermal Kc. What is left out for
  one of these reasons is counted and named by the search and by the checker. In these two files nothing is left out.

**cp/R >= 5/2.** H is below 5/2 by about 1.74e-9 at 1456.31 K (the value at this one temperature, not a proven maximum),
which rounding of the printed digits can explain. N is below by about 1.36e-3 near 2115.17 K, which rounding cannot explain.

## How the verdicts depend on the assumptions

- **Zeros.** N is the only continuity refutation that flips if the zeros are treated as rounded values: the search
  then finds no refutation. The checker does not verify that none exists. It did verify the wide-zeros refutations of
  the other 19.
- **Truncation instead of rounding.** Compatible with continuity: 32 VERIFIED and 21 REFUTED. NO, which passes narrowly
  with rounding (box 0.957), becomes REFUTED. The checker accepted these certificates too.
- **Digits taken from Cantera's YAML file.** Compatible with continuity: 35 VERIFIED and 18 REFUTED. The YAML drops
  trailing zeros, which widens the intervals, and N and H2CN then pass. We did not run the checker's command on this variant.

## Assumptions and options

- Tmid and the range limits are exact as printed.
- Coefficients were rounded to nearest. The option `--rounding truncate` of the search assumes truncation instead. The checker has no
  such option: it reads the rule from the certificates, prints it, and gives no summary if they mix two rules.
- The sign of a printed zero is ignored: `-0.0` stands for the same interval as `0.0`.
- A zero printed with an exponent (`0.00000000E+00`) is exactly zero. Refutations of the two `compatible with ...` claims are repeated
  with such zeros treated as rounded ("wide zeros"). The table marks a verdict "flips with wide zeros" when the search then finds no
  refutation. **The checker does not verify that none exists.** If the certificate contains a wide-zeros refutation, the checker verifies it.
- Cantera YAML files can be read, but they drop trailing zeros, so the number of printed digits is unreliable. The certificates say so.
  Use the original CHEMKIN file for the continuity claim.
- An UNKNOWN comes with a reason.
- No tolerance decides a verdict. To ask whether a jump is large enough to matter, give the search your own limit with `--threshold`. It is
  compared with the g/RT and ln Kc jumps. There is no default. The checker takes the limit from the certificates and prints it: if somebody
  else made them, compare the printed limit with the one you asked for.
- The checker, `check.py`, does not import the search code, scipy or Cantera. It uses python-flint for ln Tmid, for the test that a jump
  lies in its stated interval, and for the comparison with a limit. Everything else is exact arithmetic with fractions. It reads the files with
  the same reader as the search, so a misread file would go unnoticed by both; the comparison with Cantera is under [Sources](#sources).

## What the checker does not decide

These gaps are safe: the answer is UNKNOWN or a refusal, never a wrong verdict.

- A lower bound on cp that is attained exactly at an irrational temperature inside the range.
- In the fixed layout of a CHEMKIN thermo file, some cards that a Fortran program would read: an upper temperature that touches the middle one
  without a blank, and a coefficient such as `2.000-01`. The reader stops with an error.

## Repairs of 30 December 2026

A reading of the checker in a clean room found ways to make it print something false: a wrong count of jumps above the limit, a jump of ln Kc
for a reaction with a photon, and a jump of ln Kc where the species have no common temperature range. They are repaired
([list](claims.md#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026)). The published certificates were made again,
because the text of the assumptions changed. No verdict, interval or count on this page changed.

A second reading on the same day found a jump of ln Kc that was VERIFIED for a reaction with a photon, written as the collider `(+HV)`, and two cases that
were refused although they can be decided. With truncation, constant cp/R = `2.4` stands for every value from 2.4 up to, but not including, 2.5. "Compatible with
cp/R >= 5/2" is now REFUTED for it. The certificate then says that the largest value is equal to the bound and is not attained, and gives no depth. A first
species named like `2A` is now read without a line of default temperatures.

## Comparison with an earlier float prototype

The prototype took 38 species from YAML, assumed 9 significant digits for every coefficient, and found 11 that fail the
joint test. With that same assumption we also find 11 failures among the first 38 species in the YAML order: CH3O,
HCCO, HCCOH, N, NH, NH2, NH3, NNH, NO, NO2, N2O. That its 38 species were the first 38 is our inference.

With the digits really printed in the file, 8 of those 38 fail. Coefficients written with a leading zero have fewer
significant digits, so their intervals are wider, and NH2, NNH and NO become compatible.

Two apparent differences are explained:

- The prototype's summary gave its largest g/RT jump as CH3O. That was a misquotation: its largest jump, 2.90e-6, is that
  of HCCO, the same as ours (CH3O has 2.07e-6).
- It put the lowest cp/R of N near 2112 K, and we find 2115.17 K. It sampled every 12.5 K, and 2112.5 K is the point of
  that grid nearest to 2115.17 K.

## Sources

Retrieved 2026-12-27 by `tools/fetch.py`. The files are not in this repository: we found no licence statement for the
GRI-Mech files.

| File | URL | sha256 |
|---|---|---|
| `thermo30.dat` | [GRI-Mech 3.0 thermo](http://combustion.berkeley.edu/gri-mech/version30/files30/thermo30.dat) | `8d918b771aa965fe05e8c8f1f7e926a5326ebc90e7fc923ce129dc118b634dcc` |
| `grimech30.dat` | [GRI-Mech 3.0 reactions](http://combustion.berkeley.edu/gri-mech/version30/files30/grimech30.dat) | `a7726208619d27b50e43b9fb6b27dc0a737003c049cc79e0a849bc75301cd763` |
| `h2o2.inp` | [Cantera 2.4.0](https://raw.githubusercontent.com/Cantera/cantera/v2.4.0/data/inputs/h2o2.inp) | `5bfb5182ae08490991e0c4980a0b29f6e32daa672986b972e821d05b33c12843` |

Our reading of `thermo30.dat` agrees with Cantera's `gri30.yaml`: 53 species with 3 temperatures and 14 coefficients
each, no differences (`uv run python tools/compare_yaml.py cache/thermo30.dat`).

## Not checked

- Whether the thermo values are right. We compared nothing with measurements or with other thermo tables.
- Whether the data were in fact rounded to nearest, or whether the authors intended cp, h and s to be continuous.
- Continuity of derivatives of cp at Tmid, and anything outside the stated temperature ranges (for ln Kc: outside the range common to
  the species that take part).
- Rate parameters, and the effect of any jump on a simulation.
- The 16 GRI-Mech 3.0 reactions that are irreversible or have their own reverse rate.
