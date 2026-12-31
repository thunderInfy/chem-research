# Detailed balance of explicit reverse rates

2026-12-28. Made with `chemcert.balance` (what each claim means: [claims.md](claims.md); how to run it: [below](#running-the-programs)).

A CHEMKIN mechanism can give its own reverse rate for a reaction (`REV`). Then kf/kr is fixed by the file, and it need
not equal the equilibrium constant of any thermodynamic data. We ask two questions:

1. How far are the kf/kr from the nearest thermodynamically consistent set, whatever the thermo data?
   size(T) is the smallest value, over all thermo data, of max |ln(kf/kr) - ln Kc| over the tested reactions.
2. How far are they from the mechanism's own thermo file?

A lower bound on size(T) is a cycle of reactions whose net reaction is empty: ln Kc adds up to 0 around it for any
thermo data. An upper bound is a set of free energies, one number per species. These are free numbers, or free
functions of T for a whole range. They are not a NASA fit, and their cp, h and s need not be realistic. "Some thermo data" in this note means that.
So size(T) within F at every T says that suitable numbers exist at each T; it does not say that one thermo file with realistic data gives them.

**Effect on a simulation.** For one n-heptane/air mixture, making the 301 entries that are off by more than 10 consistent
with the thermo file changes the computed ignition delay by up to 8.1 % if kr is replaced, and by up to 14.3 % if kf is
([ignition-delay.md](ignition-delay.md)). Other mixtures, mechanisms and quantities are not tested.

**Resolution.** A small size means little if the printed digits are too coarse to show a larger one. So the tables give
the resolution beside the size as printed. For the worst cycle c found at T it is sum |c_r| u_r / sum |c_r|, where u_r is
how far rounding of the printed rate parameters can move ln(kf_r/kr_r) in the direction that shrinks |sum c ln(kf/kr)|.
An as-printed size below the resolution can be explained by rounding along that cycle. The resolution belongs to that one
cycle and is not a bound over all cycles, so it can jump where the worst cycle changes. It is informational.

A size is a maximum over the tested reactions, so one bad line is enough to make it large. It does not say which line is
bad: several can share the maximum. For n-heptane the more useful number is how many entries are off:
see [How many entries are off](#how-many-entries-are-off).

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
| largest size(T) | 0.05644 to 0.05655 (factor 1.058 to 1.059) | 0 |
| smallest size(T) | 0.03027 to 0.03038 (factor 1.030 to 1.031) | 0 |

So the printed kf/kr are not exactly consistent with any thermo data, at any T in the range: at least one is off by a
factor of 1.030 or more. But they are compatible with zero inconsistency within the printed digits: at every T, some
rate parameters that round to the printed ones are consistent. This is a weak statement, because the digits are coarse.
Along the worst cycle the resolution is 0.085 to 0.116 (computed in floats, not certified), more than the size at every T
listed, so the check could not have seen an inconsistency along that cycle smaller than about a factor of 1.09 to 1.12
(from the same floats). The consistent parameters may
differ from one T to the next; we have not shown that one set works at every T. This holds for every claim "compatible with ...
at every T in the range": the rate parameters are chosen anew at each T, and the checker prints that.

| T/K | size as printed | resolution | own thermo as printed | own thermo within digits | least squares (17 entries) |
|---|---|---|---|---|---|
| 300 | 0.056445 | 0.116017 | 0.144244 | 0.002964 | 0.130059 |
| 512 | 0.042708 | 0.097033 | 0.112966 | 0.001283 | 0.088650 |
| 1081 | 0.033645 | 0.086391 | 0.055392 | 0 | 0.064676 |
| 2052 | 0.030862 | 0.085087 | 0.042789 | 0 | 0.059984 |
| 3500 | 0.030376 | 0.086873 | 0.128167 | 0.039000 | 0.060564 |

Lower and upper bounds on size(T) differ by about 1e-12 at each of the 24 temperatures. The size within the digits is 0
at all of them. Least squares is the Euclidean distance from ln(kf/kr) to the consistent set, as printed. It is computed
in floats and informational.

**Worst cycle**, at 300 K. Its net reaction is empty, and |sum c ln(kf/kr)| / sum |c| = 0.0564. (An ordinary line with M is tested: M and its
efficiencies are the same in both directions and cancel in kf/kr.)

| c | Line | Reaction | ln(kf/kr) |
|---|---|---|---|
| -1 | 31 | o2+m=o+o+m | -195.948 |
| 2 | 34 | oh+m=o+h+m | -171.342 |
| -1 | 37 | h2o+m=h+oh+m | -196.355 |
| 1 | 47 | ho2+h=oh+oh | 65.3521 |
| -1 | 51 | ho2+oh=h2o+o2 | 114.632 |

From about 332 K up, the worst cycle is h+o2=o+oh (line 20) with the dissociations of oh (34) and o2 (31).

**Own thermo.** For each entry, ln(kf/kr) - ln Kc with its sign, at that one of the 24 temperatures where its absolute value
is largest. The last columns give the distance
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

## LLNL n-heptane, version 3.1

**Result, count.** At 1000 K, whatever the thermo data, at least 196 of the 2014 tested entries have a kf/kr that is off
by more than a factor of 2, at least 80 by more than 10, and at least 11 by more than 1000. If rate parameters may be any
values that round to the printed ones, these numbers are 196, 79 and 11. Nothing is left out by a rule. The table, and
which of these numbers rest on a prototype checker, are in [How many entries are off](#how-many-entries-are-off).

**Result, size.** With F = 2, "kf/kr within F of some thermodynamic data" is REFUTED at every T from 500 to 2000 K, also when
the rate parameters may be any values that round to the printed ones. At any T in this range, whatever the thermo data,
at least one tested reaction has a kf/kr that is off by a factor of 9000 or more. That bound leaves out 19 lines with a
reverse or forward rate that is practically zero (see below). With them it is 1.5e10. All 200 certificates of the two
runs were accepted by the checker.

| Reaction lines | Count |
|---|---|
| in the file | 2827 |
| tested | 2019, as 2014 entries (5 entries combine duplicate lines) |
| excluded: `REV` with A = 0 | 412 |
| excluded: reversible without `REV`, so the reverse rate comes from the thermo data | 185 |
| excluded: no reverse rate in the file | 176 |
| excluded: pressure-dependent | 35 |
| tested with non-integer coefficients | 0 |

Every line balances exactly in elements. The tested lines involve 488 of the 654 species. The range is our choice: from
about the lowest temperatures of jet-stirred reactor experiments to flame temperatures. The thermo data of all tested
species are defined from 300 to 3500 K.

**Lines with a switched-off direction.** In 19 lines one direction has k <= 1e-10 in the units of the file (mol, cm3, s) at every T that we looked
at from 500 to 2000 K. The next slowest direction in the file is about 1e-4. It looks as if a tiny A was used where 412
other lines have A = 0. For 18 of the lines this is a rate of two molecules, in cm3/(mol s). For line 1339 it is a rate of three (HCCO + CH2 + H),
in cm6/(mol2 s), and there we compared the number only, so that choice depends on the unit. With these lines the size mostly measures how
tiny A is, so we give the result with and without them. That they are switched off is our reading of the numbers; that each of them is
inconsistent with every thermo data is not shown, since a cycle does not say which of its lines is off. This selection is ours, made by looking at the rates. The lines
are 1151, 1163, 1229, 1339, 1693, 1695, 1697, 2867, 3550, 3552, 3554, 3556, 3558, 4413, 4415, 4417, 4419, 4421 and 4423,
all but line 1339 of the types R + O2 = alkene + HO2, aldehyde + O2 and alkene + HO2.

| over 500-2000 K | as printed | factor | within the printed digits | factor |
|---|---|---|---|---|
| all 2014 entries: largest size(T) | 30.021 | 1.1e13 | 29.980 | 1.0e13 |
| all 2014 entries: smallest size(T) | 23.478 | 1.6e10 | 23.434 | 1.5e10 |
| without the 8 placeholder lines (2006 entries): largest size(T) | 30.021 | 1.1e13 | 29.980 | 1.0e13 |
| without the 8 placeholder lines (2006 entries): smallest size(T) | 23.478 | 1.6e10 | 23.434 | 1.5e10 |
| without the 19 lines (1995 entries): largest size(T) | 24.419 | 4.0e10 | 24.401 | 4.0e10 |
| without the 19 lines (1995 entries): smallest size(T) | 9.139 | 9300 | 9.109 | 9000 |

**A rule for placeholder rates.** The 19 lines were picked by looking at rates. As a second, simpler choice we fixed a rule
in advance: leave out an entry if one direction has n = 0, E = 0 and A an exact power of ten with 0 < A <= 1
(`--leave-out-placeholders`). We set the rule after seeing n-heptane, but before looking at any other mechanism. It
catches 8 lines: 1229, 1303, 1325, 1329, 1339, 1363, 4192 and 4198. Leaving them out does not change the size in any digit
shown, because the worst cycle goes through line 2867, whose tiny forward rate has A = 2.725E-19 and a nonzero E. This is a secondary
number. The main result is the count, where nothing is left out by a rule.

The certified lower and upper bounds agree in all the digits shown. That holds for the largest and the smallest size over the whole range,
not for their place: of the 24 temperatures, the size is largest at 500 K and smallest at 2000 K. Without the 19 lines:

| T/K | size as printed | resolution | size within digits | own thermo as printed | least squares (1995 entries) |
|---|---|---|---|---|---|
| 500 | 24.4191 | 0.0192 | 24.4011 | 82.288 | 193.41 |
| 762 | 16.7174 | 0.0413 | 16.6761 | 59.394 | 132.64 |
| 1031 | 13.4840 | 0.0419 | 13.4421 | 48.201 | 104.90 |
| 1480 | 10.7252 | 0.0429 | 10.6823 | 38.926 | 84.06 |
| 2000 | 9.1390 | 0.0303 | 9.1087 | 33.727 | 73.99 |

With all entries:

| T/K | size as printed | resolution | size within digits | own thermo as printed | least squares (2014 entries) |
|---|---|---|---|---|---|
| 500 | 30.0213 | 0.0413 | 29.9800 | 98.156 | 216.26 |
| 1031 | 25.480 | 0.0419 | 25.438 | 69.500 | 131.60 |
| 1480 | 24.2152 | 0.0429 | 24.1722 | 69.376 | 113.98 |
| 2000 | 23.4776 | 0.0440 | 23.4336 | 69.273 | 106.18 |

At all 24 temperatures of both runs the size is more than 200 times the resolution, so rounding cannot explain it.

**Worst cycle, all entries**, at 500 K, as printed. |sum c ln(kf/kr)| / sum |c| = 30.021:

| c | Line | Reaction | ln(kf/kr) |
|---|---|---|---|
| -1 | 2867 | TC3H6CHO+O2<=>IC3H5CHO+HO2 | -57.0266 |
| 1 | 2873 | TC3H6CHO+CH3<=>IC3H5CHO+CH4 | 65.1653 |
| 1 | 5208 | NC5H11CHO+O2<=>NC5H11CO+HO2 | 15.4018 |
| -1 | 5218 | NC5H11CHO+CH3<=>NC5H11CO+CH4 | 17.5085 |

The first two rows add up to CH3 + HO2 = CH4 + O2 with ln K = 122.2. The last two add up to its reverse, and they give
ln K = 2.1 for the same reaction.

**Worst cycle without the 19 lines**, at 500 K, as printed. |sum c ln(kf/kr)| / sum |c| = 24.419:

| c | Line | Reaction | ln(kf/kr) |
|---|---|---|---|
| -1 | 448 | CH2(S)<=>CH2 | 9.96005 |
| 1 | 482 | CH2+OH<=>CH+H2O | 16.61 |
| -1 | 688 | CH2CO+OH<=>HCCO+H2O | 14.0942 |
| 1 | 692 | CH2(S)+CH2CO<=>C2H4+CO | 101.865 |
| 1 | 706 | CH+HCCO<=>CO+C2H2 | 157.516 |
| -1 | 753 | C2H3+O2<=>C2H2+HO2 | 13.5955 |
| 2 | 1325 | C3H4-P+O2<=>HCCO+OH+CH2 | -4.85381 |
| -1 | 1327 | C3H4-P+O2<=>C3H3+HO2 | -36.1011 |
| -2 | 1329 | C3H4-P+HO2<=>C2H4+CO+OH | 9.60729 |
| 1 | 1349 | C3H4-P+C2H3<=>C3H3+C2H4 | 47.5088 |

A cycle proves that at least one of its reactions is off. It cannot say which one, whatever the size of its coefficients.
Lines 1325 and 1329 in this cycle have the reverse rate 1.000E+00 with n = E = 0, for three molecules. They fall under the rule for placeholders
[above](#llnl-n-heptane-version-31), but are not among the 19 lines.

**Own thermo.** The entries with the largest |ln(kf/kr) - ln Kc| over the 24 temperatures. A positive number means that
kf/kr is larger than Kc. Lines marked * are among the 19.

| Line | Reaction | as printed | T/K | within digits |
|---|---|---|---|---|
| 1339* | C3H4-P+O<=>HCCO+CH2+H | 98.156 | 500 | 98.149 |
| 1325 | C3H4-P+O2<=>HCCO+OH+CH2 | 82.288 | 500 | 82.276 |
| 2867* | TC3H6CHO+O2<=>IC3H5CHO+HO2 | -69.892 | 500 | 69.880 |
| 1845 | C4H6+OH<=>CH2O+C3H5-A | 62.921 | 500 | 62.909 |
| 5208 | NC5H11CHO+O2<=>NC5H11CO+HO2 | 52.086 | 500 | 52.013 |
| 4064 | NC4H9CHO+O2<=>NC4H9CO+HO2 | 52.085 | 500 | 52.012 |
| 1329 | C3H4-P+HO2<=>C2H4+CO+OH | -49.012 | 500 | 49.000 |
| 1363 | C3H4-A+HO2<=>C2H4+CO+OH | -47.444 | 500 | 47.432 |
| 1229* | C3H6+HO2<=>C3H6O1-2+OH | 45.258 | 2000 | 45.249 |
| 4192 | C2H5COC2H3+HO2<=>C2H5CO+CH2CHO+OH | 41.806 | 500 | 41.742 |

**Defects in the files that we retrieved.** By default the reader refuses the thermo file. We asked for two things, and the report and the
checker list what was done:

- `--repair-columns` accepted nine cards. In eight, the card number "4" is missing from column 80 (CPDOO, C5H81OOH5-4,
  C5H92O2-1, C5H81OOH5-4O2, C5H81OOH4-5O2, C5H81OOH3-5O2, NC5D1KET34, CY3C5H8O). In one, the phase letter is in column 44
  instead of 45 (C6H5C2H2). No number is changed.
- `--duplicates first`: 80 species of the mechanism have two thermo entries, and we use the first. The values differ for
  seven: CH2O2H, OCHO, HOCHO, HOCH2O, TC3H6OH, IC4H10 and CH3OCO. **We found no rule in the CHEMKIN documentation that we
  could read** (the format page and the Chemkin 3.6 and Ansys 2025 manuals listed below). Cantera's converter uses the
  first and stops with an error unless told to be permissive. A Cantera developer wrote in the user group that they
  believe this matches CHEMKIN. The choice does not change size(T), which uses no thermo data. It changes ln Kc of some
  reactions by up to 9.5 at 500 K (those of CH3OCO), but none of the entries in the table above.
- Four species are listed twice under `SPECIES` (TIC4H7Q2-I, IIC4H7Q2-T, IIC4H7Q2-I, CH2O2H) and are counted once.

Cantera's `ck2yaml` rejects the original files: it finds no thermo data for seven species whose card number is missing
(the eighth card, CPDOO, belongs to a species that the mechanism does not use).
For the comparison below we repaired those cards in a copy, in the same way, and used its permissive mode.

```sh
uv run python -m chemcert.balance cache/nc7_ver3.1_mech.txt cache/n_heptane_v3.1_therm.dat.txt \
    --duplicates first --repair-columns --range 500 2000 --factor 2 --out out/c7-all.json
uv run python -m chemcert.balance cache/nc7_ver3.1_mech.txt cache/n_heptane_v3.1_therm.dat.txt \
    --duplicates first --repair-columns --range 500 2000 --factor 2 --out out/c7-some.json \
    --leave-out 1151 1163 1229 1339 1693 1695 1697 2867 3550 3552 3554 3556 3558 4413 4415 4417 4419 4421 4423
uv run python -m chemcert.balance_check out/c7-all.json cache/nc7_ver3.1_mech.txt cache/n_heptane_v3.1_therm.dat.txt
```

The first two take about 2 minutes each and the check half a minute. They are not part of the merge check, which tests
only 1000 K for this mechanism.

## How many entries are off

Fix T and a factor F. N(T, F) is the smallest number of entries to leave out so that some thermo data bring every other
tested entry within F at T. An entry is what the checker tests: one line, or a sum of duplicate lines. Put differently,
for any thermo data at all, at least N entries are off by more than F at this T.

Certified bounds [lower, upper] on N, all entries included:

| T/K | F | n-heptane as printed | n-heptane within digits | hydrogen, both |
|---|---|---|---|---|
| 500 | 2 | [217, 319] | [212, 309] | [0, 0] |
| 500 | 10 | [131, 142] | [131, 138] | [0, 0] |
| 500 | 1000 | [28, 28] | [28, 28] | [0, 0] |
| 1000 | 2 | [196, 227] | [196, 222] | [0, 0] |
| 1000 | 10 | [80, 80] | [79, 79] | [0, 0] |
| 1000 | 1000 | [11, 11] | [11, 11] | [0, 0] |
| 1500 | 2 | [154, 194] | [147, 194] | [0, 0] |
| 1500 | 10 | [46, 46] | [45, 45] | [0, 0] |
| 1500 | 1000 | [8, 8] | [8, 8] | [0, 0] |
| 2000 | 2 | [138, 185] | [134, 175] | [0, 0] |
| 2000 | 10 | [38, 38] | [37, 37] | [0, 0] |
| 2000 | 1000 | [7, 7] | [7, 7] | [0, 0] |

Where the two ends are equal, N is known. The rows for 1000 K and F = 2, and all rows of n-heptane with F = 10 or 1000
except 1000 K and F = 1000 and the within-digits row at 1500 K and F = 1000, have certificates with a tree, read by the
prototype checker described below; the others are read by the merged checker. Each row is the output of a separate
search. N within the digits cannot exceed N as printed, so the rows can be combined: at 1000 K and F = 2 the lower bound
196 is from the search within the digits (the one as printed gave 191), and the upper bound 222 within the digits is
from the older certificate (the new one gives 223). The 0 for hydrogen agrees with its size, which is below ln 2 at
every T.

A secondary number: without the 8 placeholder lines (the fixed rule above, 2006 entries), N at 1000 K and F = 1000 is 7,
with bounds [7, 7] both as printed and within the digits, against 11 with all entries. The main result stays the count
with nothing left out.

What the numbers mean:

- The lower bound holds for the whole file if the 808 excluded lines are added as further entries, each of which counts as
  one when it is left out: more entries can only add cycles. It need not hold if an added line changes a tested entry, for
  example as one more term of a sum of duplicates, or if leaving out some entries costs nothing. The upper bound holds for the
  tested entries only.
- N belongs to one temperature. The entries to leave out may differ from one T to the next, so counts at different T
  must not be added or otherwise combined.
- The list behind an upper bound is one set that is sufficient. It does not say which reactions are wrong: other sets of
  the same size may exist, and a cycle never says which of its reactions is off.
- Where the interval is wide, neither end is known to be close to N. At 500 K and F = 10 the gap is 5 to 8 % of the
  upper bound, at F = 2 12 to 32 %.

**Why the bounds hold.** Let L_r = ln(kf_r/kr_r), and let S be a set of entries with thermo data that bring every entry
outside S within F. Take a cycle c, so sum_r c_r nu_r = 0 and the ln Kc cancel. If c has no entry in S, then
|sum c_r L_r| = |sum c_r (L_r - ln Kc_r)| <= ln F sum |c_r|. So every cycle that violates this inequality has an entry in
S. Give the violating cycles C weights y_C >= 0 such that for every entry, the weights of the cycles that contain it add
up to at most 1. Then sum_C y_C <= sum_C y_C |S and C| = sum_(r in S) sum_(C containing r) y_C <= |S|. As |S| is an
integer, N >= ceil(sum_C y_C). Disjoint cycles are the case y = 1. Within the digits, the same argument holds for every
choice of L in the box that rounds to the printed parameters; a cycle counts as violating only if it violates for all of
them. For the upper bound each remaining entry must be within F for some L in its own interval, which is enough because
the entries round independently.

**How the gap was closed.** With LP bounds and lists from single put-backs, 1000 K and F = 10 stood at [67, 81]. The gap
had three parts:

- *The linear program was not solved.* The bound is the largest total weight, but over the cycles that the search had.
  More cycles brought it from 67 to 77.22 (a float), so to 78. The prices do not find every useful cycle: the search
  minimises sum(price |c|), not the price of the entries used. After it found nothing below price 1 at 74.99, cycles
  from the next step raised the value further. So we do not know that 77.22 is the value over all cycles.
- *The linear program is not N.* The other 2 come from a tree. Pick an entry r. Either r is left out or it is kept, and
  both cases are treated further in the same way. At the end of a branch, let Out and Kept be the entries decided so
  far. Take weights on violating cycles that have no entry in Out, with a total of at most 1 on every entry that is not
  in Kept. An entry in Kept has no limit, because it is not in S. The proof above, for S without Out, gives
  |S| >= |Out| + ceil(sum y). S follows one branch, so N is at least the smallest of these bounds. For 80 the tree has 30 leaves and
  698 cycles.
- *The list was one too long.* There is one with 80 entries.

The problem does not split. Two entries that share no minimal cycle, directly or through others, can be treated apart.
Of the 2014 entries, 145 are in no cycle at all and the other 1869 form a single block (computed modulo a prime).

What found the better lists: keep the violating cycles found so far, look for a set one smaller than the best list that
meets all of them, and test it on the full problem. If it fails, that gives new cycles. The set is found by swapping
entries, about 3 s per round.

The tree is checked by `experiments/count1/tree_check.py`, a prototype. It tests the cycles and the list with the
functions of `chemcert.balance_count_check` and adds only the tree, in exact fractions. A single leaf can also be
exported (`--flat`) for `chemcert.balance_count_check` itself, which accepts [78, 80] for 1000 K and F = 10 as printed.
For small made-up networks both ends agree with N from all subsets, also where the linear program gives 2.5 and N is 4.
A language model of another family read the proof and the code of the tree and found both correct, with no false bound in
65,536 generated trees. It did not run real files, the installed package or the interval library, and did not test sums
with negative channels or values near a boundary. Its two findings about the printed output are repaired; it read the
version before that ([claims.md](claims.md#how-many-rate-entries-are-off-with-a-tree)).

| T/K | F | reading | before | now | linear program (float) | leaves |
|---|---|---|---|---|---|---|
| 1000 | 10 | as printed | [67, 81] | [80, 80] | 77.22 | 30 |
| 1000 | 10 | within digits | [65, 86] | [79, 79] | 76.04 | 52 |
| 500 | 1000 | as printed | [25, 28] | [28, 28] | 27.59 | 1 |
| 500 | 1000 | within digits | [25, 28] | [28, 28] | 28.00 | 1 |
| 1500 | 10 | as printed | [36, 50] | [46, 46] | 44.36 | 6 |
| 1500 | 10 | within digits | [35, 54] | [45, 45] | 43.22 | 5 |
| 2000 | 10 | as printed | [32, 41] | [38, 38] | 36.50 | 5 |
| 2000 | 10 | within digits | [30, 41] | [37, 37] | 35.54 | 4 |
| 2000 | 1000 | as printed | [6, 7] | [7, 7] | 6.40 | 1 |
| 2000 | 1000 | within digits | [6, 7] | [7, 7] | 6.40 | 1 |
| 1500 | 1000 | as printed | [7, 8] | [8, 8] | 8.00 | 1 |
| 500 | 10 | as printed | [115, 149] | [131, 142] | 127.55 | 12 |
| 500 | 10 | within digits | [114, 146] | [131, 138] | 128.28 | 21 |
| 1000 | 2 | as printed | [176, 227] | [191, 227] | 185.32 | 6 |
| 1000 | 2 | within digits | [174, 222] | [196, 223] | 191.44 | 6 |

All bounds in this table except the linear program are certified. The linear program is over the cycles known at the end
of the search; over all cycles its value can only be higher. At 1000 K and F = 2 it is certainly not solved:
the value as printed, 185.32, should be at least the 191.44 within the digits, as every cycle that violates within the
digits also violates as printed.

What stays open: 500 K at F = 10, and F = 2 at every temperature. At 500 K the time ran out (about 9 minutes for the
search and as long for the tree): each further unit of the lower bound took a tree several times slower than the one
before (30 s, 73 s, 313 s for 129, 130, 131), and the tree for 132 was not finished. For F = 2 the lower bound rose the
same way, but no list shorter than the old one was found at 1000 K as printed. 500, 1500 and 2000 K at F = 2 were not
searched again. We do not know which end is closer to N.

What did not help:

- Splitting into blocks: there is only one with cycles.
- An integer program over the known cycles in every round: the sets are good, but a round grew to 60 to 260 s with more
  cycles. In the end it gave 80 as well, in floats and in about 4 minutes, but no certificate.
- Stopping that program early at a small gap: no faster, one round in 195 s.
- Refitting parts of the list with an integer program: 83 to 81, then no further. The swaps got to 80.
- More rounds of prices alone: they stalled at 74.99.

Not tried: exact prices (an integer program for the cheapest cycle) and rounded cuts.

**How the first bounds were found.** The checker verifies closure and weights exactly, and the inequalities in ball
arithmetic, so the search may use heuristics. At 1000 K and F = 2, disjoint cycles gave 54 to 57. Short cycles with
weights gave 176. Leaving out what a plain L1 fit cannot bring within F took 368 entries. Reweighting the fit brought
that to 233, and putting entries back one at a time to 227. All of these are as printed, and only the 176 and the 227
have certificates.

```sh
uv run python -m chemcert.balance_count cache/nc7_ver3.1_mech.txt cache/n_heptane_v3.1_therm.dat.txt \
    --duplicates first --repair-columns --temperatures 500 1000 --factors 2 10 1000 --out out/c7-count-a.json
uv run python -m chemcert.balance_count cache/nc7_ver3.1_mech.txt cache/n_heptane_v3.1_therm.dat.txt \
    --duplicates first --repair-columns --temperatures 1500 2000 --factors 2 10 1000 --out out/c7-count-b.json
uv run python -m chemcert.balance_count cache/nc7_ver3.1_mech.txt cache/n_heptane_v3.1_therm.dat.txt \
    --duplicates first --repair-columns --leave-out-placeholders --temperatures 1000 --factors 1000 \
    --out out/c7-count-rule.json
uv run python -m chemcert.balance_count_check out/c7-count-a.json cache/nc7_ver3.1_mech.txt \
    cache/n_heptane_v3.1_therm.dat.txt
```

The first two searches took 13 and 10 minutes, side by side on a shared machine, and the third half a minute. They are
not part of the merge check. Checking takes 5 s for each of the first two files and 2 s for the third. For
hydrogen the search takes 3 s.

The commands above give the older bounds. For the new ones, one row at a time:

```sh
uv run python experiments/count1/tree_search.py cache/nc7_ver3.1_mech.txt cache/n_heptane_v3.1_therm.dat.txt \
    --temperature 1000 --factor 10 --seconds 900 --pool out/count-1000-10.pkl --out out/count-1000-10.json   # --within-digits
uv run python experiments/count1/tree_check.py out/count-1000-10.json cache/nc7_ver3.1_mech.txt cache/n_heptane_v3.1_therm.dat.txt
```

The search has a time limit and depends on the speed of the machine, so another run may give other cycles, another tree,
or wider bounds. The searches took 2 to 10 minutes per row from 1000 K (within digits) to 2000 K, and about 19 minutes
for each open row; 80 as printed took several runs, with 201 s for the last tree. The search for each row could start
from the cycles of an earlier one. The check of 80 takes 5 s. The certificates contain reaction lines and are not in the
repository.

## Residuals of n-heptane against its own thermo file

This section is informational. It uses floats, has no certificates, and describes patterns without proving a cause. The
residual is ln(kf/kr) - ln Kc with the thermo file that comes with the mechanism. All 2014 entries are included.
The three explanations below are guesses that we compared with the numbers. "Fits" means that a pattern agrees with the guess; it excludes no other one.

| Entries with kf/kr within | 500 K | 1000 K | 1500 K | 2000 K |
|---|---|---|---|---|
| a factor 1.1 | 925 | 1092 | 1095 | 1139 |
| 2 | 1263 | 1556 | 1628 | 1654 |
| 10 | 1722 | 1827 | 1850 | 1867 |
| 1000 | 1884 | 1926 | 1978 | 1982 |

With signs, "high" meaning that kf/kr is larger than Kc:

| kf/kr | 500 K | 1000 K | 1500 K | 2000 K |
|---|---|---|---|---|
| low by more than 1e12 | 5 | 1 | 1 | 1 |
| low by 1e3 to 1e12 | 27 | 13 | 7 | 6 |
| low by 10 to 1e3 | 71 | 35 | 28 | 23 |
| low by 2 to 10 | 128 | 122 | 110 | 98 |
| low by 1.1 to 2 | 86 | 166 | 220 | 258 |
| within 1.1 | 925 | 1092 | 1095 | 1139 |
| high by 1.1 to 2 | 252 | 298 | 313 | 257 |
| high by 2 to 10 | 331 | 149 | 112 | 115 |
| high by 10 to 1e3 | 91 | 64 | 100 | 92 |
| high by 1e3 to 1e12 | 80 | 66 | 23 | 22 |
| high by more than 1e12 | 18 | 8 | 5 | 3 |

There is no shift common to all entries. The median residual is 0.049, 0.001, -0.011 and -0.006, and about half of the
entries agree within 10 %. The rest is a long tail, longer on the high side. So most of these reverse rates look as if
they were computed from this thermo file or a very similar one, and a minority do not.

We tried three explanations for the minority. "Large" means off by more than a factor of 10: 292 entries at 500 K, 187
at 1000 K, 164 at 1500 K and 147 at 2000 K.

**Different thermo versions: fits some entries, not most.**

- For: the 17 entries of alkanes and isobutene from C3 up with O2CHO = HO2CHO are off by similar amounts, all but one by
  a factor of about 10 to 75 at 1000 K (line 2737 is the exception). The three entries of the same pair with CH2O and CH3OCH3,
  and as HO2CHO = OCHO + OH, agree within 1.1. That is what older data for this pair would do. It is not a clean shift:
  the residuals at 1000 K are about 3.3 for some of these entries and 2.3 for others.
- Against: `--duplicates last` makes the agreement worse, not better. 882 instead of 925 entries are within 1.1 at 500 K,
  and 317 instead of 292 are large. At 1000 K it is 1045 instead of 1092, and 205 instead of 187. The 13 entries of
  CH3OCO are within a factor of 1.4 at 1000 K with the first thermo entry, and off by 200 to 300 with the last. Two entries improve
  strongly (lines 303 and 1026). So the file's `REV` rates mostly go with the first entries.
- Against: for most species with a high share of large residuals, the others agree well. Of the 22 entries with C3H3,
  11 are large at 1000 K, and 10 of the other 11 are within 1.1. Wrong data for C3H3 would move them all.
- The authors' section comments do not help. From line 4256 on, some comments name a source, but before it, where 159 of
  the 187 are, we found none. By line number, the share at 1000 K is 17 to 19 % at lines 1000 to 1999 and 4000 to 4499,
  and at most 11 % elsewhere.

**A narrow fit range: fits few of the large ones, as far as we looked.** Of 12 temperatures from 300 to 3000 K, 1590 entries are within a factor
of 10 at all, 106 at none and 318 at some. If a fit were good in a window and bad outside, we would see entries within 1.1
at three neighbouring temperatures and far off elsewhere. 113 entries do this with "far off" meaning more than 2: 110
below the window and 3 above it. With "far off" meaning more than 10, only 4 do. So a limited range may explain moderate
deviations at low T. For the large ones we do not see it; a window narrower than three of our temperatures would not show. Most residuals shrink as T rises: of the 301 entries off by more than 10
somewhere from 500 to 2000 K, 237 do so at every step. That is also what a wrong reverse activation energy looks like.

**Reverse rates set by hand: fits the most entries, but not all.**

- All 7 steps with three or more molecules on one side are large at 500, 1000 and 2000 K, and 5 of 7 at 1500 K. Six of
  them have the reverse rate 1.000E+00 with n = E = 0, and one has 1.000E-30.
- At 1000 K, 79 of the 451 entries (18 %) whose `REV` has n = 0 and a round A (one or two digits) are large, 81 of the
  424 (19 %) whose `REV` occurs on 5 or more lines, and 69 of the 1405 (5 %) with none of these traits.
- A few rates account for much of it. `REV` 1.440E+10 with E = 15000 cal/mol occurs 34 times, all for RO2 + RH = RO2H + R
  or the like, and all 34 are high by about 2000 to 5000 at 1000 K. All 9 with 2.000E+10 and E = 15000 are large as well.
  A rate shared by a class of reactions can come from a rule or from one fit used for all; the file does not say which.
- Repetition alone is no sign of trouble. Of the 42 rates that occur on 5 or more lines, 32 have no large entry at
  1000 K. For example, 7.540E+12 with E = 0 for RO2 = R + O2 agrees within 2 %. There the forward
  rate looks computed from the reverse one.
- 68 large entries at 1000 K have a `REV` that occurs only once, and 69 have none of the three traits. These hypotheses
  leave them unexplained.

```sh
uv run python -m chemcert.balance_residuals cache/nc7_ver3.1_mech.txt cache/n_heptane_v3.1_therm.dat.txt \
    --duplicates first --repair-columns --temperatures 500 1000 1500 2000
```

It takes a few seconds. The numbers on single species, single rates and windows come from one-off scripts on the same
residuals.

## Running the programs

`chemcert.balance` bounds how far the kf/kr of a mechanism are from the nearest set that some thermodynamic data could give, and from the
mechanism's own thermo file. You give the temperature range and the factor F that matters to you; neither has a default.

```sh
uv run python -m chemcert.balance cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt \
    --range 300 3500 --factor 2 --out out/h2-balance.json
uv run python -m chemcert.balance_check out/h2-balance.json cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt
```

- The claims are about one T, every T in the range, or some T in the range. The last two are proved between the listed temperatures too.
  Each claim is decided twice: `as printed`, and as `compatible with ...`, where rate parameters may be any values that round to the
  printed digits.
- "Some thermodynamic data" and "the file's thermo data" are different claims. The first is decided with free energies that need
  not belong to any thermo file, the second with the file alone.
- REFUTED for "some thermodynamic data" comes with a cycle of reactions whose net reaction is empty. No thermo data can reproduce these
  kf/kr within F, at the T of the claim. It does not mean that the mechanism is wrong: some authors choose measured rates for both directions on purpose.
- VERIFIED comes with one free energy per species. These are free numbers, not a fit that you could use as thermo data.
- Lines with non-integer coefficients are marked as lumped, by the search and by the checker: for them kf/kr = Kc is a formal
  test of mass action. Other lumped steps cannot be recognised from the file.
- Reactions whose k depends on pressure (falloff, PLOG) and those without two explicit rates are not tested. An ordinary line with M is: M cancels in kf/kr. The report counts every excluded line by reason.
  Duplicate lines are tested as a sum.
- You have to trust `balance_check.py`, `mechanism.py`, `reader.py` and the helpers they use from `check.py`; the full list is in
  [claims.md](claims.md#forward-and-reverse-rates-against-thermodynamics). You do not have to trust `balance_search.py`.

*Options.* Two accept defective thermo files, which are errors otherwise: `--duplicates first` (or `last`) says which entry counts for a
species that has several, and `--repair-columns` accepts a missing or shifted card number or phase letter. `--leave-out LINE...` leaves out
reactions by line number, and `--leave-out-placeholders` those with a placeholder rate: one direction has n = 0, E = 0 and A an exact power
of ten with 0 < A <= 1. The certificates record these choices. The report and the checker print them, with every card that was repaired
and every line that was left out. The checker takes the lines from the certificate ("left out by the certificate"). It does not test that
they follow the rule for placeholders, or that you asked for them: compare the printed list with your own.

*How many entries are off.* `chemcert.balance_count` bounds N(T, F), defined [above](#how-many-entries-are-off). The lower bound comes from
cycles that cannot have all their entries within F, with weights. The upper bound is a list of entries that is enough to leave out, with
the free energies for the rest: one sufficient set, not "the wrong reactions". The output is an interval at each T, without a verdict.
You do not have to trust `balance_count_search.py`; `balance_count_check.py` is a separate checker.

```sh
uv run python -m chemcert.balance_count cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt \
    --temperatures 500 1000 1500 2000 --factors 2 10 1000 --out out/h2-count.json
uv run python -m chemcert.balance_count_check out/h2-count.json cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt
```

*Residuals.* `chemcert.balance_residuals` prints how far each entry is from the mechanism's own thermo file: a histogram with signs, the
number within a factor 1.1, 2, 10 and 1000, and what the large ones have in common. It uses floats and proves nothing.

## What is certified and what is only sampled

- Certified at each listed T and F, but not between them: the bounds on N.
- Certified over the whole range, not only at samples: the numbers in the tables of largest and smallest sizes, and the
  verdicts for F. The checker does it in this way:
  - *Largest size, lower bound:* one cycle at one T.
  - *Largest size, upper bound:* free energies at 24 temperatures, the first and the last being the ends of the range. Between two neighbours each g_k(T) is a + e/T
    through both values. For every entry the checker proves on the whole interval that ln(kf/kr) differs from the ln Kc of these g by no more than the
    bound. With one Arrhenius form on each side the difference is p + q ln T + r/T, which has at most one stationary point, T = r/q, so the ends and
    that point are enough. With a sum of duplicate lines it uses the mean value theorem in ball arithmetic and halves the interval where that is
    not sharp enough.
  - *Smallest size, lower bound:* the range is cut into pieces that must join and cover it, with one cycle for each piece, tested on the whole piece in the same way.
  - *Smallest size, upper bound:* free energies at one T.
- Certified at each listed T, but not between them: size(T), and the comparison with the own thermo.
- Not certified: the resolution, the least-squares sizes, which cycle is worst for hydrogen above 332 K, and our choice
  of the 19 n-heptane lines.
- The checker re-reads both files with the same reader as the search. As a cross-check, the species, stoichiometry,
  third-body efficiencies and rate parameters of both mechanisms agree with those that Cantera's `ck2yaml` reads (in [the comparison of the survey](survey.md#is-the-reader-right-comparison-with-cantera)
  the rate constants at 500, 1000 and 2000 K within a relative 1e-9). Our ln Kc
  agrees with Cantera's within 1e-10, at 300, 1000, 1710 and 3500 K for hydrogen and at 500, 1391 and 2000 K for
  n-heptane.

## Assumptions that matter

- Ideal gas, mass action, and every tested line with integer coefficients an elementary step, which the file cannot show. A line with
  non-integer coefficients is a lumped or global step: for it the test is formal mass action.
- The tests against the file's own thermo data use the low polynomial at Tmid itself, and rate constants for concentrations in mol/cm3. The
  output prints both. For free thermodynamic data neither matters: the free g_k take up a change of unit.
- R = 8.31446261815324 J/(mol K) and 1 cal = 4.184 J. The authors may have used slightly different values.
- "Within the printed digits" means rounding to nearest, with trailing zeros counted as digits. A zero printed with an
  exponent (`0.E0`) is exact. A zero without one (`0.`) stands for an interval, also as a pre-exponential factor: a duplicate line with
  A = `0.` can then contribute to its sum. The sign of a printed zero is ignored: `-0.` stands for the same interval as `0.`. Both
  ends of an interval belong to it, so a value halfway between two printed ones (a tie) may round to either. What happens if the
  lowest value of a rate is not positive is described under [What stays undecided](#what-stays-undecided).
- Which lines have both directions is decided by the printed values: a direction whose A are all printed as zero is
  missing, and the entry is excluded, also from the claims within the printed digits.
- A `REV` line shares the third-body efficiencies of its reaction, so M cancels in kf/kr. If all efficiencies are zero there is
  no collider and nothing to cancel: such a line is excluded, with that reason.
- All species of a tested line are gases, also one that stands on both sides and cancels.
- A NASA7 record of a YAML file without `reference-pressure` is taken at 1 atm, which is Cantera's default and is printed. A
  number without a unit has the pressure unit that the `units` of the file, of the species list or of the record give, and Pa
  if none does. So does Cantera: its documentation says that `units` apply to
  "[any nested lists and mappings](https://cantera.org/3.2/yaml/general.html)", with inner values before outer ones and Cantera's defaults after
  them, and its source reads the field with
  [`convert("reference-pressure", "Pa", OneAtm)`](https://github.com/Cantera/cantera/blob/v3.2.0/src/thermo/SpeciesThermoFactory.cpp).
  Cantera 3.2.0 gave the values we expect for units at each of these places.
- The thermo card of oh has a digit in column 79, to which the format gives no meaning. The reader ignores it and says so.
  The same holds for 1325 cards of the n-heptane thermo file.

## What stays undecided

A sum of duplicate lines can have a negative term, for example A = `1` and `-.5` in one direction and `.50` in the other. Within the
printed digits the lowest value of such a sum may be zero or negative, and then ln k has no lower end. What the checker does then:

- It never answers VERIFIED at a T where a tested rate has such an end. An upper bound needs both ends of every entry.
- It can still answer REFUTED for free thermodynamic data. A cycle uses one end of ln(kf/kr) for each of its entries: the lower end where its
  coefficient is positive, the upper end where it is negative. The proof goes through if these ends exist, whatever the other ends do.
- It can still answer REFUTED for the file's own thermo data, by another entry whose two ends exist.
- The lower end of a count works the same way: each of its cycles needs only the ends that it uses.

This is sound. Suppose that some values that round to the printed ones satisfy the claim. An equilibrium constant is positive, so kf/kr is positive for every
entry: kf and kr have the same sign. The lower end of ln(kf/kr) exists only if the lowest kf is positive, and the upper end only if the lowest kr
is. So for an entry with one of its ends, one of the two rates is positive for all values within the digits, and here the other one is too. Then ln(kf/kr) exists
and lies above that lower end, or below that upper end. These are the only facts that the proof uses, so its bound holds for the supposed values,
and it says that the claim fails for them. Nothing is used about the entries outside the proof.

In every other case the answer is UNKNOWN or the certificate is refused, also where a sharper argument could decide. This is safe.

## Repairs of 30 December 2026

A reading of the checkers in a clean room found ways to make them print something false. The worst: a duplicate line with A = `0.` was dropped
from the claims within the printed digits, so these could be falsely REFUTED and the count could be too high. The repairs are listed in
[claims.md](claims.md#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026). None of the five mechanisms tested for detailed balance has a zero A
in a tested entry, and no verdict, bound or count on this page changed when we ran everything again.

A second reading on the same day found no false verdict of these two checkers. It found that the options in a certificate were tested only in its first record,
and that this page promised UNKNOWN in cases where the checker rightly answers REFUTED. The section above is new.

## Sources

Retrieved by `tools/fetch.py`. The files are not in this repository: we found no licence statement.

| File | URL | sha256 |
|---|---|---|
| `h2_v1b_mech.txt` | [LLNL](https://combustion.llnl.gov/sites/combustion/files/h2_v1b_mech.txt) | `d4743672e08e0290f0dc6e4f21f1c93a8ba4489e249d5f158a28fb4198dd408b` |
| `h2_v1a_therm.txt` | [LLNL](https://combustion.llnl.gov/sites/combustion/files/h2_v1a_therm.txt) | `f0bcea410d1920f7af8242810cee8c8d4270f24f735de3a5d95e55794113bb58` |
| `nc7_ver3.1_mech.txt` | [LLNL](https://combustion.llnl.gov/sites/combustion/files/nc7_ver3.1_mech.txt) | `ea0980fcb6415b0508dd31fbab2e3f765bc01b10783fb9455baf906e61c68089` |
| `n_heptane_v3.1_therm.dat.txt` | [LLNL](https://combustion.llnl.gov/sites/combustion/files/n_heptane_v3.1_therm.dat.txt) | `8ca731f7b2768aa31a5cee0075205d3c54e477f03641e4015c6dd5a89020522a` |

- Hydrogen mechanism: Ó Conaire et al. (2004), Int. J. Chem. Kinet. 36:603-622; file version 1b of 3 December 2004.
- n-Heptane mechanism: Mehl et al. (2011), Proc. Combust. Inst. 33:193-200; file version 3.1, corrected March 2012.
- Several thermo entries: the [format page](https://shepherd.caltech.edu/EDL/PublicResources/sdt/formats/chemkin.html),
  the CHEMKIN Collection 3.6 manual (2000) and the Ansys Chemkin-Pro Input Manual 2025 R2 state no rule. Cantera:
  [`ck2yaml.py`](https://raw.githubusercontent.com/Cantera/cantera/main/interfaces/cython/cantera/ck2yaml.py) and the
  [user group](https://groups.google.com/g/cantera-users/c/QtqxU3OvGTA).
- Schmitz (2000), J. Chem. Phys. 112:10714-10717.
- Jenkinson and Goutsias (2011), BMC Syst. Biol. 5:64.
- Venot et al. (2012), [arXiv:1208.0560](https://arxiv.org/abs/1208.0560): an example of authors who choose measured
  rates in both directions on purpose. A refuted claim says that no thermo data can reproduce the kf/kr, not that the
  mechanism is wrong.
