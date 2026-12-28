# Detailed balance of explicit reverse rates

2026-12-28. Made with `chemcert.balance` (see the [README](../README.md) for the method and how to run it).

A CHEMKIN mechanism can give its own reverse rate for a reaction (`REV`). Then kf/kr is fixed by the file, and it need
not equal the equilibrium constant of any thermodynamic data. We ask two questions:

1. How far are the kf/kr from the nearest thermodynamically consistent set, whatever the thermo data?
   size(T) is the smallest value, over all thermo data, of max |ln(kf/kr) - ln Kc| over the tested reactions.
2. How far are they from the mechanism's own thermo file?

A lower bound on size(T) is a cycle of reactions whose net reaction is empty: ln Kc adds up to 0 around it for any
thermo data. An upper bound is a set of free energies, one number per species. These are free numbers, or free
functions of T for a whole range. They are not a NASA fit, and their cp, h and s need not be realistic.

## What was known

Cycle conditions that need no thermo data, including for combustion (Schmitz 2000), tests of published models, and the
smallest correction in the least-squares norm (Jenkinson and Goutsias 2011) are not new. We found no precedent for
guaranteed bounds that allow for the printed digits and come with a certificate that can be re-checked, or for a
numerical test of the `REV` rates of a published combustion mechanism. Using the largest deviation instead of least
squares is ordinary linear programming. See [prior-art.md](prior-art.md).

## LLNL hydrogen, version 1b

All 100 certificates were accepted by the checker.

| Reaction lines | Count |
|---|---|
| tested | 19, as 17 entries (lines 53+56 and 70+73 are duplicates, and only their sums are tested) |
| excluded: pressure-dependent (falloff), lines 40 and 59 | 2 |
| tested with non-integer coefficients | 0 |

Every line balances exactly in elements. The 17 entries involve 8 species and have rank 6, so there are 11 independent
cycles (13 if the duplicate lines are counted separately). The range is 300 to 3500 K, the widest on which the thermo
data of all tested species are defined.

**Result.** With the user factor F = 2, the kf/kr are VERIFIED to be within F of some thermodynamic data at every T from
300 to 3500 K, as printed. The certified sizes are much smaller than ln 2 = 0.693:

| over 300-3500 K | as printed | within the printed digits |
|---|---|---|
| largest size(T) | 0.05645 to 0.05655 (factor 1.058) | 0 |
| smallest size(T) | 0.03027 to 0.03038 (factor 1.031) | 0 |

So the printed kf/kr are not exactly consistent with any thermo data, at any T in the range: at least one is off by a
factor of 1.030 or more. The printed digits explain all of it. At every T, some rate parameters that round to the
printed ones are consistent. These values may differ from one T to the next; we have not shown that one set works at
every T.

| T/K | size as printed | own thermo as printed | own thermo within digits | least squares (17 entries) |
|---|---|---|---|---|
| 300 | 0.056445 | 0.144244 | 0.002964 | 0.130059 |
| 512 | 0.042708 | 0.112966 | 0.001283 | 0.088650 |
| 1081 | 0.033645 | 0.055392 | 0 | 0.064676 |
| 2052 | 0.030862 | 0.042789 | 0 | 0.059984 |
| 3500 | 0.030376 | 0.128167 | 0.039000 | 0.060564 |

Lower and upper bounds on size(T) differ by about 1e-12 at each of the 24 temperatures. The size within the digits is 0
at all of them. Least squares is the Euclidean distance from ln(kf/kr) to the consistent set, as printed. It is computed
in floats and informational.

**Worst cycle**, at 300 K. Its net reaction is empty, and |sum c ln(kf/kr)| / sum |c| = 0.0564:

| c | Line | Reaction | ln(kf/kr) |
|---|---|---|---|
| -1 | 31 | o2+m=o+o+m | -195.948 |
| 2 | 34 | oh+m=o+h+m | -171.342 |
| -1 | 37 | h2o+m=h+oh+m | -196.355 |
| 1 | 47 | ho2+h=oh+oh | 65.3521 |
| -1 | 51 | ho2+oh=h2o+o2 | 114.632 |

From about 332 K up, the worst cycle is h+o2=o+oh (line 20) with the dissociations of oh (34) and o2 (31).

**Own thermo.** Largest ln(kf/kr) - ln Kc of each entry over the 24 temperatures. The last columns give the distance
that rounding of the rate parameters cannot explain. The thermo coefficients are taken as exact.

| Line | Reaction | as printed | T/K | within digits | T/K |
|---|---|---|---|---|---|
| 37 | h2o+m=h+oh+m | -0.144244 | 300 | 0.039000 | 3500 |
| 34 | oh+m=o+h+m | 0.114972 | 460 | 0.024559 | 3500 |
| 28 | h2+m=h+h+m | 0.108092 | 3500 | 0.018746 | 3500 |
| 31 | o2+m=o+o+m | -0.078102 | 300 | 0 | all |
| 70+73 | h2o2+oh=h2o+ho2 | -0.074087 | 3500 | 0 | all |
| 26 | o+h2o=oh+oh | -0.068397 | 300 | 0.001623 | 300 |
| 53+56 | h2o2+o2=ho2+ho2 | -0.067398 | 3500 | 0 | all |
| 45 | ho2+h=h2+o2 | -0.057850 | 300 | 0 | all |
| 24 | oh+h2=h+h2o | 0.057698 | 300 | 0 | all |
| 49 | ho2+o=oh+o2 | -0.057179 | 300 | 0 | all |
| 68 | h2o2+o=oh+ho2 | -0.056264 | 300 | 0 | all |
| 47 | ho2+h=oh+oh | -0.054356 | 300 | 0 | all |
| 66 | h2o2+h=h2+ho2 | -0.052175 | 300 | 0 | all |
| 20 | h+o2=o+oh | 0.046599 | 460 | 0 | all |
| 64 | h2o2+h=h2o+oh | -0.040844 | 300 | 0 | all |
| 51 | ho2+oh=h2o+o2 | 0.016264 | 1657 | 0 | all |
| 22 | o+h2=h+oh | -0.013771 | 413 | 0 | all |

At every sampled T the reverse rates are within a factor of 1.16 of the ones that the thermo file gives.

## What is certified and what is only sampled

- Certified over the whole range, not only at samples: the four numbers in the table of largest and smallest sizes, and
  the verdicts for F.
- Certified at each listed T, but not between them: size(T), and the comparison with the own thermo.
- Not certified: the least-squares sizes, and the statement about which cycle is worst above 332 K.
- The checker re-reads both files with the same reader as the search. As a cross-check, the species, stoichiometry,
  third-body efficiencies and rate parameters of hydrogen equal those that Cantera's `ck2yaml` reads, and our ln Kc
  agrees with Cantera's within 1e-10 at 300, 1000, 1710 and 3500 K.

## Assumptions that matter

- Ideal gas, mass action, and every tested line an elementary step. The file cannot show otherwise, except through
  non-integer coefficients.
- R = 8.31446261815324 J/(mol K) and 1 cal = 4.184 J. The authors may have used slightly different values.
- "Within the printed digits" means rounding to nearest, with trailing zeros counted as digits. A zero printed with an
  exponent is exact.
- A `REV` line shares the third-body efficiencies of its reaction, so M cancels in kf/kr.
- The thermo card of oh has a digit in column 79, to which the format gives no meaning. The reader ignores it and says so.

## Sources

Retrieved by `tools/fetch.py`. The files are not in this repository: we found no licence statement.

| File | URL | sha256 |
|---|---|---|
| `h2_v1b_mech.txt` | [LLNL](https://combustion.llnl.gov/sites/combustion/files/h2_v1b_mech.txt) | `d4743672e08e0290f0dc6e4f21f1c93a8ba4489e249d5f158a28fb4198dd408b` |
| `h2_v1a_therm.txt` | [LLNL](https://combustion.llnl.gov/sites/combustion/files/h2_v1a_therm.txt) | `f0bcea410d1920f7af8242810cee8c8d4270f24f735de3a5d95e55794113bb58` |

- Hydrogen mechanism: Ó Conaire et al. (2004), Int. J. Chem. Kinet. 36:603-622; file version 1b of 3 December 2004.
- Schmitz (2000), J. Chem. Phys. 112:10714-10717.
- Jenkinson and Goutsias (2011), BMC Syst. Biol. 5:64.
- Venot et al. (2012), [arXiv:1208.0560](https://arxiv.org/abs/1208.0560): an example of authors who choose measured
  rates in both directions on purpose. A refuted claim says that no thermo data can reproduce the kf/kr, not that the
  mechanism is wrong.
