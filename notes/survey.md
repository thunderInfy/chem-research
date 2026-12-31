# What our checks find in 13 public mechanisms, and what they do not cover

2026-12-28. Made with the existing checks of `chemcert`; the scripts are in `experiments/survey1`, the commands at the end.

We ran the same checks on every mechanism of `data/mechanisms.toml` that we could obtain: 13 of 14. USC Mech II is
missing: its links for reactions and thermo data gave HTTP 400 again on 2026-12-28.

**How they were chosen.** The list was committed on 27 December 2026, before the scripts and the results of this survey (28 December). It has public
mechanisms in CHEMKIN format whose reactions, thermo and transport data we could find for download. We wrote down no rule for the choice.
So the 13 are not a sample of all mechanisms, and the counts here do not say how common such findings are elsewhere.

The tables count verdicts, and next to them what was **not tested**. They are no ranking: the mechanisms differ in size, in
purpose and in how much of them we can test. Chen et al. (2017) and Yalamanchi et al. (2020) screened
published mechanisms against collision limits over a temperature range before us ([prior-art.md](prior-art.md)), and the lists
of the second contain [most of what we find](#which-of-these-were-known) in AramcoMech 3.0 and FFCM-1. What
we add is a proof for the whole temperature range, with a certificate that a separate program checks. For PLOG rates the proof covers every pressure too, with the usual interpolation in ln P
([the argument and its assumptions](collision-limit.md#plog-rates-at-every-pressure)). We found no precedent for these proofs
in what we read.

**Words.** DUPLICATE lines are lines of one reaction whose rates are added. A PLOG line has rates at several printed pressures. REV gives a
printed reverse rate. Tmid is the temperature where a thermo card changes from one polynomial to the other. F is the factor in front of the limit.

**What a verdict means.** k_lim is the Lennard-Jones collision rate, a yardstick from a model and no law of nature
([what it can and cannot say](collision-limit.md#what-the-limit-is)). REFUTED says "k exceeds
F times the Lennard-Jones collision rate at one exact temperature", and that is all that is proved. VERIFIED says that k is not above
F times that rate at any temperature of the range; it may be equal. A reverse rate from
thermo data is kf/Kc, so a large one can come from kf or from a thermo card. Where we name a likely cause below, it is marked
as inferred. For four places we compared the numbers with the literature and with other versions of the files, and for four
PLOG lines we looked for the range of the fit: [survey-sources.md](survey-sources.md). VERIFIED for a sum over a pair that is "incomplete" is about the listed channels only.
The definitions are in [collision-limit.md](collision-limit.md).

**A hole in the reader, found and repaired on 2026-12-29.** Inside REACTIONS our reader took a line whose first word is SPEC or SPECIES for a species list, so a reaction that
starts with a species of that name was dropped without a remark. Every table here was first made with that reader. We repaired it the same day: the reader refuses what it does not understand exactly, and every line is
accounted for ([the rule and the later repairs](attack-moving-frame.md#the-reader-after-the-repair)). The old and the repaired reader give the same species, reactions and thermo data on all 13 files, and the
[comparison with Cantera's converter](#is-the-reader-right-comparison-with-cantera), repeated with the repaired reader, leaves no difference unexplained. **The survey of all 13 mechanisms was then run and checked again with the repaired reader (`tools/recheck.py --all`): the published numbers are the same.**

**The numbers here come from commit `6935c3f`** (30 December 2026): with the code of that commit the survey was run and checked again for all 13 mechanisms, and the result files and
tables were written again. Against the files before it, one bound changed: in CRECK on 300-2500 K, for 21865r, 2 C7H7 => C6H5C2H4C6H5, the
lower bound within the digits is 4.758 k_lim where it was 4.766, for the direction and for its sum. It stays REFUTED at F = 1 and 2. The part "transport entries differ" is new in the files. Nothing
else in them is different, and no number in the tables of this note is.
A later repair of the checker (commit `c38c80d`, same day) changed the reason why two directions of iso-octane are not tested, 5296r and 5298r, on both ranges: from
"no transport data" to "a transport line cannot be read". The file of iso-octane and the tables of the directions not tested are from after that repair. No verdict, bound or total changed.

**Correction (2026-12-29).** For falloff lines this note and our certificates spoke about the limit P -> infinity. What was tested is the
printed kinf(T). No verdict changes, but what the verdicts say does: [the correction](#correction-29-december-2026-falloff-lines).

**Every certificate behind these tables was accepted by its separate checker.** That rests on our reader, the checker and its arithmetic
([what has gone wrong there](claims.md)). Anyone can repeat it: the hashes of the input files are in `data/mechanisms.toml`, the
[commands](#commands) at the end. The element balance is a count in exact
arithmetic without a certificate; a second count from Cantera's objects gave the same reactions. No verdict in these tables is UNKNOWN. Directions with
[transport entries that differ](collision-limit.md#transport-entries-that-differ-only-refuted) are not in them; there UNKNOWN is common, since such a
direction is never VERIFIED.

## Rates against the collision limit, 500-2000 K

A plain floating-point grid of three temperatures (500, 1000 and 2000 K) finds all 56 directions above 10 k_lim on this range: the
55 of the base set and the one with transport entries that differ. A grid every 50 K finds every direction above 1, 2, 10 or 100
k_lim, here and on 300-2500 K. The certificate adds that nothing between the samples was left out, and the bounds
([the comparison](#what-a-plain-grid-of-temperatures-finds)).

Each cell gives the number of directions REFUTED at F = 1 / 2 / 10 / 100, of the number tested. The rest are VERIFIED.
"High-pressure limit" is the printed kinf(T) of a falloff line, not the rate at any pressure ([correction](#correction-29-december-2026-falloff-lines)).
"Not tested" counts directions too, those of falloff lines included; the reasons are in the next table. PLOG lines have a column
of their own: VERIFIED there means at every pressure, REFUTED means at one printed pressure and one temperature.

<!-- table collision 500-2000 -->
| Mechanism | forward | explicit reverse | reverse from thermo | PLOG, at any P | high-pressure limit | not tested | of these, for the thermo range | REFUTED not shown to hold within the digits |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 0 / 0 / 0 / 0 of 13 | 0 / 0 / 0 / 0 of 13 | - | - | 0 / 0 / 0 / 0 of 2 | 10 | 0 | 0 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 2 / 1 / 0 / 0 of 32 | - | 0 / 0 / 0 / 0 of 30 | - | 0 / 0 / 0 / 0 of 3 | 22 | 0 | 0 / 1 / 0 / 0 |
| Galway syngas/NOx 2017 (Zhang et al.) | 2 / 1 / 0 / 0 of 208 | - | 2 / 2 / 1 / 0 of 199 | 0 / 0 / 0 / 0 of 4 | 0 / 0 / 0 / 0 of 12 | 63 | 0 | 0 |
| San Diego mechanism | 0 / 0 / 0 / 0 of 217 | - | 1 / 1 / 1 / 1 of 203 | - | 1 / 1 / 0 / 0 of 23 | 93 | 0 | 0 |
| FFCM-1 | 1 / 0 / 0 / 0 of 243 | - | 0 / 0 / 0 / 0 of 228 | - | 0 / 0 / 0 / 0 of 29 | 68 | 0 | 0 |
| GRI-Mech 3.0 | 1 / 1 / 0 / 0 of 273 | - | 1 / 1 / 0 / 0 of 256 | - | 1 / 0 / 0 / 0 of 29 | 86 | 0 | 0 |
| LLNL ethanol (Marinov) | 1 / 1 / 1 / 0 of 318 | - | 2 / 2 / 2 / 1 of 283 | - | 2 / 2 / 0 / 0 of 30 | 122 | 0 | 0 / 1 / 1 / 0 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 7 / 4 / 0 / 0 of 413 | - | 17 / 13 / 9 / 9 of 389 | - | 2 / 2 / 2 / 2 of 14 | 178 | 0 | 2 / 1 / 0 / 0 |
| JetSurF 2.0 | 3 / 1 / 0 / 0 of 1545 | - | 13 / 9 / 7 / 5 of 1328 | - | 4 / 4 / 1 / 0 of 262 | 1179 | 0 | 0 |
| LLNL n-heptane 3.1 | 1 / 1 / 0 / 0 of 1864 | 20 / 14 / 2 / 0 of 1866 | 0 / 0 / 0 / 0 of 50 | - | 6 / 5 / 4 / 2 of 34 | 1830 | 0 | 0 |
| AramcoMech 3.0 | 7 / 2 / 1 / 0 of 2037 | - | 15 / 15 / 9 / 5 of 1766 | 7 / 5 / 0 / 0 of 504 | 4 / 2 / 1 / 1 of 54 | 1598 | 0 | 0 |
| LLNL iso-octane 3 | 1 / 1 / 0 / 0 of 2413 | 32 / 26 / 5 / 0 of 2715 | 0 / 0 / 0 / 0 of 24 | - | 6 / 5 / 4 / 2 of 32 | 2398 | 0 | 0 / 0 / 2 / 0 |
| CRECK C1-C16 high temperature | 3 / 2 / 1 / 1 of 11138 | - | 4 / 3 / 3 / 1 of 707 | 3 / 2 / 1 / 0 of 208 | 3 / 0 / 0 / 0 of 38 | 16777 | 0 | 0 |
<!-- end -->

The last column counts the REFUTED verdicts, at the same four factors, that are not shown to hold for every set of numbers that
rounds to the printed digits: at the temperature of the certificate our lower bound over all such sets is not above F. Whether one
of these sets stays at or under F times the limit on the whole range is not checked. The verdicts hold for the numbers as printed.

### What a plain grid of temperatures finds

What does the certificate find that a few temperatures and floating-point numbers do not? `experiments/survey1/compare_grid.py`
compares the two. The rules and the expectations below were written down and committed before the first run.

**Rules.** All 13 mechanisms, both ranges, F = 1, 2, 10 and 100. Files, parser, first card of a repeated species, tested
directions, groups of DUPLICATE lines of one form, k_lim halved for A + A, the printed kinf(T) of a falloff line and the printed
pressures of a PLOG line are those of the survey. Only the search over T differs: k/k_lim is computed in floats at the
temperatures of a grid, and the largest value is compared with F. At a Tmid the data below it count. The grids are
(a) 500, 1000 and 2000 K, on the wide range 300, 1000 and 2500 K; (b) every 50 K, both ends included. Any other grid would be
marked as added later. "Missed" means REFUTED by the certificate but not above F at any temperature of the grid. "Only the grid"
means above F on the grid but not REFUTED. The directions with transport entries that differ are counted apart, with the
largest k_lim of any choice of entries, as in the survey. Every missed direction is listed.

**Expected, not run.** Grid (a) finds all 56 directions above 10 k_lim on 500-2000 K (55 of the base set and one with transport
entries that differ), since almost all certificates name an end of the range as their temperature. Grid (b) misses very few at F = 1. No direction is above F
only on a grid. If so, the certificate gives few findings that a grid does not give. What it adds is then the proof that nothing
lies between the samples, and the bounds.

**What came out** (30 December 2026, one run). Each cell gives the number of directions REFUTED by the certificate / missed by grid (a) / missed by
grid (b). On 500-2000 K:

<!-- table grid 500-2000 -->
| Mechanism | F = 1 | F = 2 | F = 10 | F = 100 |
| --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 2 / 0 / 0 | 1 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| Galway syngas/NOx 2017 (Zhang et al.) | 4 / 0 / 0 | 3 / 0 / 0 | 1 / 0 / 0 | 0 / 0 / 0 |
| San Diego mechanism | 2 / 0 / 0 | 2 / 0 / 0 | 1 / 0 / 0 | 1 / 0 / 0 |
| FFCM-1 | 1 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| GRI-Mech 3.0 | 3 / 0 / 0 | 2 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| LLNL ethanol (Marinov) | 5 / 0 / 0 | 5 / 0 / 0 | 3 / 0 / 0 | 1 / 0 / 0 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 26 / 0 / 0 | 19 / 0 / 0 | 11 / 0 / 0 | 11 / 0 / 0 |
| JetSurF 2.0 | 20 / 0 / 0 | 14 / 0 / 0 | 8 / 0 / 0 | 5 / 0 / 0 |
| LLNL n-heptane 3.1 | 27 / 0 / 0 | 20 / 0 / 0 | 6 / 0 / 0 | 2 / 0 / 0 |
| AramcoMech 3.0 | 33 / 0 / 0 | 24 / 0 / 0 | 11 / 0 / 0 | 6 / 0 / 0 |
| LLNL iso-octane 3 | 39 / 0 / 0 | 32 / 0 / 0 | 9 / 0 / 0 | 2 / 0 / 0 |
| CRECK C1-C16 high temperature | 13 / 0 / 0 | 7 / 0 / 0 | 5 / 0 / 0 | 2 / 0 / 0 |
| **all 13** | 175 / 0 / 0 | 129 / 0 / 0 | 55 / 0 / 0 | 30 / 0 / 0 |
| **all 13, transport entries differ** | 7 / 1 / 0 | 3 / 0 / 0 | 1 / 0 / 0 | 0 / 0 / 0 |
| **both together** | 182 / 1 / 0 | 132 / 0 / 0 | 56 / 0 / 0 | 30 / 0 / 0 |
<!-- end -->

On 300-2500 K:

<!-- table grid 300-2500 -->
| Mechanism | F = 1 | F = 2 | F = 10 | F = 100 |
| --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 4 / 0 / 0 | 2 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| Galway syngas/NOx 2017 (Zhang et al.) | 7 / 0 / 0 | 4 / 0 / 0 | 2 / 0 / 0 | 2 / 0 / 0 |
| San Diego mechanism | 9 / 0 / 0 | 8 / 0 / 0 | 4 / 0 / 0 | 3 / 0 / 0 |
| FFCM-1 | 4 / 0 / 0 | 1 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| GRI-Mech 3.0 | 4 / 0 / 0 | 2 / 0 / 0 | 2 / 0 / 0 | 0 / 0 / 0 |
| LLNL ethanol (Marinov) | 8 / 0 / 0 | 6 / 1 / 0 | 5 / 1 / 0 | 4 / 0 / 0 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 40 / 0 / 0 | 30 / 0 / 0 | 21 / 0 / 0 | 15 / 0 / 0 |
| JetSurF 2.0 | 25 / 1 / 0 | 18 / 0 / 0 | 14 / 0 / 0 | 11 / 0 / 0 |
| LLNL n-heptane 3.1 | 34 / 0 / 0 | 28 / 0 / 0 | 22 / 0 / 0 | 16 / 0 / 0 |
| AramcoMech 3.0 | 59 / 1 / 0 | 45 / 2 / 0 | 24 / 0 / 0 | 16 / 0 / 0 |
| LLNL iso-octane 3 | 46 / 0 / 0 | 40 / 0 / 0 | 35 / 0 / 0 | 24 / 0 / 0 |
| CRECK C1-C16 high temperature | 31 / 2 / 0 | 23 / 2 / 0 | 11 / 0 / 0 | 6 / 0 / 0 |
| **all 13** | 271 / 4 / 0 | 207 / 5 / 0 | 140 / 1 / 0 | 97 / 0 / 0 |
| **all 13, transport entries differ** | 19 / 1 / 0 | 15 / 0 / 0 | 7 / 0 / 0 | 3 / 0 / 0 |
| **both together** | 290 / 5 / 0 | 222 / 5 / 0 | 147 / 1 / 0 | 100 / 0 / 0 |
<!-- end -->

- **Grid (b), every 50 K, misses nothing**, at any F and on both ranges. We expected a few misses at F = 1.
- **Grid (a), three temperatures, finds all 56 directions above 10 k_lim on 500-2000 K**, as expected. On that range it misses one
  direction at F = 1. On 300-2500 K it misses eight directions at one F or more, one of them above 10 k_lim: 308f of LLNL ethanol.
- No direction is above F only on a grid, so there is nothing to explain there.

Every direction that a grid misses, with the certified lower bound at its temperature (rounded to 1 K) and the largest ratio on the grid:

<!-- table grid missed -->
| Mechanism | Range, K | Direction | Lines | Certified, at least | Three temperatures | Every 50 K |
| --- | --- | --- | --- | --- | --- | --- |
| LLNL ethanol (Marinov) | 300-2500 | `c2h3+ch3=>c3h6` | 308f | 10.66 at 528 K | F = 2, 10: 1.1407 at 1000 K | finds it |
| JetSurF 2.0 | 300-2500 | `C5H8-13+H=>PXC5H9` | 2092r | 1.633 at 408 K | F = 1: 0.78266 at 300 K | finds it |
| AramcoMech 3.0 | 300-2500 | `CH3+NC3H7(+M)=>C4H10(+M)` | 3563r | 4.363 at 496 K | F = 1, 2: 0.86323 at 300 K | finds it |
| AramcoMech 3.0 | 300-2500 | `2 C3H5-A=>C6H101-5` | 6534r | 2.074 at 482 K | F = 2: 1.7457 at 300 K | finds it |
| CRECK C1-C16 high temperature | 500-2000 | `C2H5+OH=>C2H5OH` [transport entries differ] | 1076r | 1.109 at 819 K | F = 1: 0.93152 at 1000 K | finds it |
| CRECK C1-C16 high temperature | 300-2500 | `CH3+NC3H7(+M)=>NC4H10(+M)` | 2197r | 1.69 at 547 K | F = 1: 0.41034 at 1000 K | finds it |
| CRECK C1-C16 high temperature | 300-2500 | `C6H4OH+O2=>OOC6H4OH` | 19443f | 3.552 at 447 K | F = 1, 2: 0.10642 at 300 K | finds it |
| CRECK C1-C16 high temperature | 300-2500 | `2 C3H5-A=>DIALLYL` | 17392r | 2.025 at 485 K | F = 2: 1.6703 at 300 K | finds it |
| CRECK C1-C16 high temperature | 300-2500 | `C2H5+OH=>C2H5OH` [transport entries differ] | 1076r | 1.109 at 819 K | F = 1: 0.93152 at 1000 K | finds it |
<!-- end -->

So for these 13 files the certificate gives no finding that a grid every 50 K does not give. What it adds is the proof that nothing
lies between the samples, a bound at an exact temperature, and VERIFIED for the other directions, which no grid can give. That a grid
every 50 K was enough is known only after the comparison. It is no general rule: `tests/test_compare_grid.py` has a rate constant
that reaches 1.005 k_lim at 525 K and is below k_lim at every multiple of 50 K. The comparison is about directions, not about the sums over all channels of a pair.

## Not tested, by reason

<!-- table not tested 500-2000 -->
| Mechanism | one reactant | third body | 3 or more reactants | no reverse (=>) | thermo range | transport entries differ | no transport data | A = 0 | no thermo data | other rate form | a transport line cannot be read | all |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 2 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 10 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 6 | 12 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 22 |
| Galway syngas/NOx 2017 (Zhang et al.) | 24 | 30 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 63 |
| San Diego mechanism | 41 | 30 | 22 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 93 |
| FFCM-1 | 33 | 11 | 11 | 13 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 68 |
| GRI-Mech 3.0 | 30 | 24 | 16 | 16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 86 |
| LLNL ethanol (Marinov) | 51 | 32 | 39 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 122 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 73 | 36 | 6 | 63 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 178 |
| JetSurF 2.0 | 911 | 21 | 82 | 76 | 0 | 86 | 0 | 0 | 3 | 0 | 0 | 1179 |
| LLNL n-heptane 3.1 | 1112 | 22 | 343 | 176 | 0 | 100 | 0 | 77 | 0 | 0 | 0 | 1830 |
| AramcoMech 3.0 | 1181 | 20 | 15 | 334 | 0 | 48 | 0 | 0 | 0 | 0 | 0 | 1598 |
| LLNL iso-octane 3 | 1388 | 22 | 489 | 0 | 0 | 196 | 122 | 179 | 0 | 0 | 2 | 2398 |
| CRECK C1-C16 high temperature | 959 | 23 | 5 | 13007 | 0 | 2783 | 0 | 0 | 0 | 0 | 0 | 16777 |
<!-- end -->

These are directions. The next table gives for each reason also the number of reaction lines, in brackets. A line with two reasons, one for each
direction, counts under both and once in "lines they belong to". The lines come from the mechanism files, read by the checker
(`experiments/survey1/not_tested.py`); the directions are the same as above, by reason and in total.

<!-- table lines not tested 500-2000 -->
| Mechanism | reaction lines in the file | directions not compared | lines they belong to | of these, neither direction compared | one reactant | third body | 3 or more reactants | no reverse (=>) | transport entries differ | no transport data | A = 0 | no thermo data | other rate form | a transport line cannot be read |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 21 | 10 | 6 | 4 | 2 (2) | 8 (4) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 48 | 22 | 15 | 7 | 6 (6) | 12 (6) | 0 | 2 (2) | 0 | 0 | 0 | 0 | 2 (1) | 0 |
| Galway syngas/NOx 2017 (Zhang et al.) | 251 | 63 | 46 | 17 | 24 (22) | 30 (15) | 0 | 9 (9) | 0 | 0 | 0 | 0 | 0 | 0 |
| San Diego mechanism | 271 | 93 | 75 | 18 | 41 (41) | 30 (15) | 22 (22) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| FFCM-1 | 291 | 68 | 58 | 10 | 33 (32) | 11 (6) | 11 (11) | 13 (13) | 0 | 0 | 0 | 0 | 0 | 0 |
| GRI-Mech 3.0 | 325 | 86 | 74 | 12 | 30 (30) | 24 (12) | 16 (16) | 16 (16) | 0 | 0 | 0 | 0 | 0 | 0 |
| LLNL ethanol (Marinov) | 383 | 122 | 102 | 20 | 51 (49) | 32 (16) | 39 (39) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 505 | 178 | 150 | 28 | 73 (68) | 36 (18) | 6 (6) | 63 (63) | 0 | 0 | 0 | 0 | 0 | 0 |
| JetSurF 2.0 | 2163 | 1179 | 938 | 241 | 911 (734) | 21 (11) | 82 (82) | 76 (76) | 86 (76) | 0 | 0 | 3 (2) | 0 | 0 |
| LLNL n-heptane 3.1 | 2827 | 1830 | 1450 | 380 | 1112 (1001) | 22 (11) | 343 (343) | 176 (176) | 100 (97) | 0 | 77 (77) | 0 | 0 | 0 |
| AramcoMech 3.0 | 3037 | 1598 | 1341 | 257 | 1181 (1030) | 20 (10) | 15 (15) | 334 (334) | 48 (48) | 0 | 0 | 0 | 0 | 0 |
| LLNL iso-octane 3 | 3796 | 2398 | 1947 | 451 | 1388 (1252) | 22 (11) | 489 (489) | 0 | 196 (182) | 122 (110) | 179 (179) | 0 | 0 | 2 (2) |
| CRECK C1-C16 high temperature | 14462 | 16777 | 14000 | 2777 | 959 (922) | 23 (12) | 5 (5) | 13007 (13007) | 2783 (2675) | 0 | 0 | 0 | 0 | 0 |
<!-- end -->

- **One reactant, 3 or more reactants, third body.** The limit is for two molecules that collide. A reaction with a third body
  is outside this test of two molecules. The printed high-pressure rate constant kinf(T) of a falloff reaction is tested as its own class.
  PLOG lines are counted under the same reasons. None is left out because of its form. M on both sides of a PLOG line is a
  label and no third body ([sources](collision-limit.md#plog-rates-at-every-pressure)).
- **No reverse.** The direction does not exist in the file.
- **Thermo range.** A reverse rate from thermo data is left out unless every card it needs covers the whole range
  (`THERMO_RANGE` in `collision_check.py`). Forward and explicit reverse rates use no thermo data. So no violation here
  rests on extrapolated thermo data. For this reason no direction is left out on 500-2000 K, and 164 are on
  300-2500 K (table below). The other reasons in this list leave out directions on both ranges, and there too a rate above the limit can be missed.
- **A = 0.** The LLNL files switch a printed reverse rate off this way.
- **No transport data.** 27 species of iso-octane have no entry in its transport file. **A transport line cannot be read.** IC5H7O in iso-octane:
  its only line, 1713, is cut short. It is a reactant of 5296r and 5298r.
- **No thermo data.** HCCOH in JetSurF 2.0, see below. **Other rate form.** The line with a photon (`HV`) in Galway 2013.
- **Transport entries that differ.** A direction with such a species is not in these tables, since nothing in the file says
  which one holds. For thermo data we use the first entry. That is our choice: Cantera's converter does the same when it is told to be
  permissive, and the CHEMKIN documentation that we could read states no rule ([detailed-balance.md](detailed-balance.md)). Since 30 December 2026 the checker can refute such
  a direction [for all entries at once](collision-limit.md#transport-entries-that-differ-only-refuted). These are listed there, not here: on 500-2000 K five of
  CRECK, one of them above 10 k_lim, and two of AramcoMech.

## Sums over all channels of a pair, 500-2000 K

All reactions of A + B together against the same limit (`--total`). Cells as above.

<!-- table total 500-2000 -->
| Mechanism | complete | complete for P -> 0 | with high-pressure limits | incomplete | no k_lim | only channels left out |
| --- | --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 0 / 0 / 0 / 0 of 19 | 0 / 0 / 0 / 0 of 3 | 0 / 0 / 0 / 0 of 2 | - | 0 | 3 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 2 / 1 / 0 / 0 of 44 | 0 / 0 / 0 / 0 of 3 | 0 / 0 / 0 / 0 of 3 | - | 1 | 5 |
| Galway syngas/NOx 2017 (Zhang et al.) | 4 / 3 / 1 / 0 of 239 | 0 / 0 / 0 / 0 of 17 | 0 / 0 / 0 / 0 of 12 | - | 0 | 6 |
| San Diego mechanism | 1 / 1 / 1 / 1 of 266 | 0 / 0 / 0 / 0 of 24 | 1 / 1 / 0 / 0 of 22 | - | 0 | 9 |
| FFCM-1 | 1 / 0 / 0 / 0 of 260 | 0 / 0 / 0 / 0 of 29 | 1 / 0 / 0 / 0 of 27 | - | 0 | 3 |
| GRI-Mech 3.0 | 2 / 2 / 0 / 0 of 297 | 0 / 0 / 0 / 0 of 36 | 1 / 0 / 0 / 0 of 28 | - | 0 | 4 |
| LLNL ethanol (Marinov) | 3 / 3 / 3 / 1 of 359 | 0 / 0 / 0 / 0 of 35 | 2 / 2 / 0 / 0 of 27 | - | 0 | 6 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 25 / 16 / 8 / 8 of 509 | 0 / 0 / 0 / 0 of 16 | 2 / 2 / 2 / 2 of 13 | 0 / 0 / 0 / 0 of 8 | 0 | 5 |
| JetSurF 2.0 | 17 / 10 / 7 / 5 of 1607 | 0 / 0 / 0 / 0 of 149 | 4 / 4 / 1 / 0 of 237 | 0 / 0 / 0 / 0 of 2 | 38 | 94 |
| LLNL n-heptane 3.1 | 21 / 15 / 2 / 0 of 2602 | 0 / 0 / 0 / 0 of 28 | 6 / 5 / 4 / 2 of 33 | - | 77 | 15 |
| AramcoMech 3.0 | 26 / 22 / 10 / 5 of 2775 | 0 / 0 / 0 / 0 of 41 | 4 / 2 / 1 / 1 of 48 | - | 33 | 15 |
| LLNL iso-octane 3 | 33 / 27 / 5 / 0 of 3518 | 0 / 0 / 0 / 0 of 28 | 6 / 5 / 4 / 2 of 31 | - | 238 | 13 |
| CRECK C1-C16 high temperature | 13 / 7 / 5 / 2 of 7271 | 0 / 0 / 0 / 0 of 32 | 3 / 0 / 0 / 0 of 36 | - | 1585 | 14 |
<!-- end -->

"Complete" means that every channel of the pair in the file is in the sum. "No k_lim": transport data are missing or differ.
PLOG channels are in the sums, which then hold at every pressure: VERIFIED for all P, REFUTED at one printed pressure. The sums
"with high-pressure limits" are another matter: they add the printed kinf(T) of falloff lines and take PLOG lines at their highest
printed pressure. So they mix the two and are not the total rate at any pressure
([the argument](collision-limit.md#plog-rates-at-every-pressure), with the counts before PLOG was added). How many sums have a
PLOG channel, and why some are still incomplete:

<!-- table total PLOG -->
| Mechanism | T (K) | complete | complete for P -> 0 | with high-pressure limits | incomplete | PLOG lines with different pressures | left out of the incomplete sums |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Galway syngas/NOx 2017 (Zhang et al.) | 500-2000 | 4 | 0 | 0 | 0 | 0 | - |
| Galway syngas/NOx 2017 (Zhang et al.) | 300-2500 | 4 | 0 | 0 | 0 | 0 | - |
| AramcoMech 3.0 | 500-2000 | 188 | 10 | 9 | 0 | 18 | - |
| AramcoMech 3.0 | 300-2500 | 166 | 9 | 8 | 16 | 17 | thermo range 44; falloff, vanishes as P -> 0 1 |
| CRECK C1-C16 high temperature | 500-2000 | 118 | 9 | 9 | 0 | 12 | - |
| CRECK C1-C16 high temperature | 300-2500 | 118 | 9 | 9 | 0 | 12 | - |
<!-- end -->

The last column counts directions, not pairs. For the pairs complete for P -> 0, falloff lines and third bodies are left
out. In every REFUTED pair, on both ranges, each left-out rate is proved to be defined and not negative at the temperature where the pair is
REFUTED. So each of these REFUTED holds for the total too, at that temperature; the sums with high-pressure limits are no totals. For five
REFUTED sums on 300-2500 K, all incomplete, this is so at the temperature of the certificate, 300 K, but not proved on the whole range,
because a left-out reverse rate needs thermo data that end at 2000 K: C4H71-3+HO2, C4H7O2-1+OH, C4H5-N+OH and C4H5-I+HO2 in AramcoMech 3.0
and C5H5+OH in JetSurF 2.0. Their certificates say nothing about the total at other temperatures. How the statement about these five was
first published without a certificate is told in [claims.md](claims.md#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026).

### Pairs REFUTED only in total

Pairs whose sum exceeds F times the Lennard-Jones collision rate although no single direction does, at any temperature of the
range or any pressure. "Any" pressure means that the pair has no PLOG channel. With high-pressure limits the sum is one of printed
constants, not of rates at a pressure: no pressure applies to it, and the table has "none". It can count collisions twice, so its cause is ambiguous.

<!-- table only in total -->
| Mechanism | T (K) | pair | kind | lines | F | sum/k_lim at least | each direction at most | at T (K) | at P (atm) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| San Diego mechanism | 300-2500 | CH3 + HCO | complete | 75f + 159r + 217r + 226r | 1 | 1.131 | 0.9801 | 300 | any |
| FFCM-1 | 500-2000 | C2H5 + H | with high-pressure limits | 206r + 414f + 409f | 1 | 1.164 | 0.8316 | 554 | none |
| FFCM-1 | 300-2500 | C2H5 + H | with high-pressure limits | 206r + 414f + 409f | 1 | 1.164 | 0.8321 | 554 | none |
| FFCM-1 | 300-2500 | CH3CO + O | complete | 363f + 364f | 1 | 1.046 | 0.7929 | 300 | any |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 500-2000 | C2H + O2 | complete | 650f + 651f + 652f + 653f + 1124f + 1132f | 1 | 1.406 | 0.9287 | 500 | any |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 500-2000 | AC3H5 + CH3 | complete | 856f + 955r + 978r + 991r + 1061r | 1 | 1.021 | 0.4725 | 500 | any |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 300-2500 | C4H7 + H | complete | 940f + 957r + 977r + 990r | 2 | 2.364 | 1.579 | 300 | any |
| JetSurF 2.0 | 500-2000 | O + tC4H9 | complete | 1769f + 1770f | 1 | 1.261 | 0.6373 | 500 | any |
| JetSurF 2.0 | 300-2500 | O + tC4H9 | complete | 1769f + 1770f | 1 | 1.383 | 0.699 | 300 | any |
| JetSurF 2.0 | 300-2500 | NC8H18 + O | complete | 2566f + 2567f + 2568f + 2569f | 1 | 1.059 | 0.2863 | 2500 | any |
| JetSurF 2.0 | 300-2500 | NC9H20 + O | complete | 2703f + 2704f + 2705f + 2706f + 2707f | 1 | 1.146 | 0.2733 | 2500 | any |
| JetSurF 2.0 | 300-2500 | NC10H22 + O | complete | 2849f + 2850f + 2851f + 2852f + 2853f | 1 | 1.226 | 0.2615 | 2500 | any |
| JetSurF 2.0 | 300-2500 | NC11H24 + O | complete | 3002f + 3003f + 3004f + 3005f + 3006f + 3007f | 1 | 1.31 | 0.2529 | 2500 | any |
| JetSurF 2.0 | 300-2500 | NC12H26 + O | complete | 3423f + 3424f + 3425f + 3426f + 3427f + 3428f | 1 | 1.374 | 0.242 | 2500 | any |
| LLNL n-heptane 3.1 | 300-2500 | HCO + OH | complete | 235f + 269r + 283r | 1 | 1.051 | 0.5364 | 300 | any |
| AramcoMech 3.0 | 500-2000 | C4H61-3OOH4 + HO2 | complete | 5815f + 5817f | 2 | 2.583 | 1.305 | 500 | any |
| AramcoMech 3.0 | 300-2500 | IC4H8O + OH | complete | 3886f + 3985r + 4348r + 4353r | 1 | 1.294 | 0.9281 | 2500 | 0.013 |
| LLNL iso-octane 3 | 300-2500 | HCO + OH | complete | 277f + 311r + 325r | 1 | 1.051 | 0.5364 | 300 | any |
| CRECK C1-C16 high temperature | 500-2000 | C3H5-A + OH | complete | 1400r + 1522f + 1569f + 3001f + 10386r | 1 | 1.01 | 0.9797 | 500 | 0.1 |
| CRECK C1-C16 high temperature | 500-2000 | C6H5O + O | complete | 19435r + 19455r + 19603f + 19795f | 1 | 1.309 | 0.9921 | 500 | 8.5 |
| CRECK C1-C16 high temperature | 500-2000 | O + RC9H11 | complete | 25108f + 25110f | 1 | 1.109 | 0.8846 | 500 | any |
| CRECK C1-C16 high temperature | 300-2500 | HCCO + OH | complete | 1046f + 2955f + 2967r | 1 | 1.089 | 0.9952 | 300 | any |
| CRECK C1-C16 high temperature | 300-2500 | C10H7CH2 + O | complete | 21376f + 21409f | 1 | 1.044 | 0.8329 | 300 | any |
| CRECK C1-C16 high temperature | 300-2500 | O + RC9H11 | complete | 25108f + 25110f | 1 | 1.189 | 0.9484 | 300 | any |
<!-- end -->

All of the REFUTED here in the three files with PLOG survive within the printed digits. In only one pair does the excess
depend on a PLOG channel: IC4H8O + OH in AramcoMech 3.0, where 4348r gives 0.92 and 3985r 0.31. In C3H5-A + OH and C6H5O + O
of CRECK the PLOG channels (1569f; 19435r) add less than 1e-4 k_lim. There 10386r gives 0.97 of 1.01, and 19795f and 19603f
give 0.98 and 0.33.

### Sums with PLOG against Cantera

We took every sum with a PLOG channel at the T and P of its certificate, and added the rates of all two-molecule reactions of
A + B that Cantera finds in its converted file. For high-pressure limits that includes the printed kinf. The number of channels agrees
for every sum.

<!-- table cantera total -->
| Mechanism | T (K) | sums with PLOG | of these REFUTED at F = 1 | largest relative difference | sums with other channels | incomplete, compared apart |
| --- | --- | --- | --- | --- | --- | --- |
| Galway syngas/NOx 2017 (Zhang et al.) | 500-2000 | 4 | 0 | 1.7e-07 | 0 | 0 |
| Galway syngas/NOx 2017 (Zhang et al.) | 300-2500 | 4 | 0 | 7.9e-08 | 0 | 0 |
| AramcoMech 3.0 | 500-2000 | 207 | 7 | 4.0e-07 | 0 | 0 |
| AramcoMech 3.0 | 300-2500 | 199 | 13 | 7.1e-07 | 0 | 16 |
| CRECK C1-C16 high temperature | 500-2000 | 136 | 6 | 6.1e-07 | 0 | 0 |
| CRECK C1-C16 high temperature | 300-2500 | 136 | 8 | 8.0e-07 | 0 | 0 |
<!-- end -->

The differences come from the certificates, which store the lower bound rounded down to seven or eight digits: apart from the
incomplete sums, which we did not check for this, Cantera's value is always above it by less than one unit of the last stored
digit. For the incomplete sums we also added the channels that we leave out. Most change little, but C4H6 + OH in AramcoMech
on 300-2500 K goes from 0.17 to 4.0 k_lim at 399 K and 1 atm. Cantera uses thermo data outside their range for that, which we
do not. It shows that VERIFIED for an incomplete pair is not a statement about the total.

## PLOG rates at every pressure

Only three of the 13 files have PLOG lines. "Tested" counts directions of single lines; the next columns count the sums over
duplicate lines that the verdicts are about.

<!-- table PLOG -->
| Mechanism | T (K) | PLOG lines | directions | tested | as sums over duplicates | sums of several lines | of these with different pressures | REFUTED at 1 / 2 / 10 / 100 | not tested |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Galway syngas/NOx 2017 (Zhang et al.) | 500-2000 | 3 | 6 | 4 | 4 | 0 | 0 | 0 / 0 / 0 / 0 of 4 | one reactant 2 |
| Galway syngas/NOx 2017 (Zhang et al.) | 300-2500 | 3 | 6 | 4 | 4 | 0 | 0 | 0 / 0 / 0 / 0 of 4 | one reactant 2 |
| AramcoMech 3.0 | 500-2000 | 504 | 1008 | 589 | 504 | 85 | 1 | 7 / 5 / 0 / 0 of 504 | one reactant 376; no reverse (=>) 25; 3 or more reactants 9; transport entries differ 9 |
| AramcoMech 3.0 | 300-2500 | 504 | 1008 | 561 | 482 | 79 | 1 | 13 / 13 / 8 / 4 of 482 | one reactant 376; thermo range 28; no reverse (=>) 25; 3 or more reactants 9; transport entries differ 9 |
| CRECK C1-C16 high temperature | 500-2000 | 306 | 612 | 247 | 208 | 39 | 0 | 3 / 2 / 1 / 0 of 208 | one reactant 189; transport entries differ 139; no reverse (=>) 37 |
| CRECK C1-C16 high temperature | 300-2500 | 306 | 612 | 247 | 208 | 39 | 0 | 5 / 3 / 1 / 1 of 208 | one reactant 189; transport entries differ 139; no reverse (=>) 37 |
<!-- end -->

All other tested directions are VERIFIED at every pressure; none is UNKNOWN. In these files no table has a repeated, single
or out-of-order pressure, and none has a negative A. The sum at each printed pressure is strictly positive, as the argument needs. In CRECK, lines 1330 and 1338 are duplicates of
a falloff line. Their verdict is about the PLOG part alone.

Above F = 10 on 500-2000 K:

<!-- table findings PLOG 500-2000 -->
| Mechanism | direction | line | k/k_lim at least | at T (K) | at P (atm) |
| --- | --- | --- | --- | --- | --- |
| CRECK C1-C16 high temperature | `CH3C6H4+O2=>O2C6H4CH3` | 19885f | 30.9 | 500 | 0.1 |
<!-- end -->

In AramcoMech 3.0 nothing is above F = 10 on this range. The largest ratios are 3.48 (line 3072, C3H3+H=>C3H4-A) and 3.27
(line 3069, C3H3+H=>C3H4-P), both at 500 K and 1 atm. The findings on 300-2500 K, with what the files print, are
[below](#plog-rates-on-the-wider-range).

## Element and charge balance of all reactions

Exact, for every line, whatever its rate form: PLOG, falloff and one-way lines included. The composition comes from the
thermo cards, so an imbalance can lie in the card or in the reaction. Reactions we cannot decide are counted apart, never as
balanced.

<!-- table elements -->
| Mechanism | reactions | unbalanced | of these with non-integer coefficients | undecided | reactions with non-integer coefficients |
| --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 21 | 0 | 0 | 0 | 0 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 48 | 0 | 0 | 1 | 0 |
| Galway syngas/NOx 2017 (Zhang et al.) | 251 | 0 | 0 | 0 | 0 |
| San Diego mechanism | 271 | 0 | 0 | 0 | 0 |
| FFCM-1 | 291 | 0 | 0 | 0 | 0 |
| GRI-Mech 3.0 | 325 | 0 | 0 | 0 | 0 |
| LLNL ethanol (Marinov) | 383 | 0 | 0 | 0 | 0 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 505 | 0 | 0 | 0 | 0 |
| JetSurF 2.0 | 2163 | 0 | 0 | 2 | 0 |
| LLNL n-heptane 3.1 | 2827 | 0 | 0 | 0 | 0 |
| AramcoMech 3.0 | 3037 | 0 | 0 | 0 | 1 |
| LLNL iso-octane 3 | 3796 | 0 | 0 | 0 | 0 |
| CRECK C1-C16 high temperature | 14462 | 113 | 113 | 0 | 3202 |
<!-- end -->

In 12 mechanisms no reaction that we can decide is unbalanced. In CRECK 113 of 14462 do not balance exactly. All 113 are lumped steps with
coefficients printed to 15 decimals, such as `0.666666675047105BIN1B` in line 21556, and the largest imbalance is 2e-14 atoms.
Inferred: that is the rounding of the coefficients. We did not check
whether some coefficients within the printed digits balance exactly. `results/unbalanced.csv` lists each by line with its
elements and amounts. No decided reaction with integer coefficients is unbalanced in any mechanism.

Undecided are line 190 of Galway 2013 (`HV`) and lines 763 and 838 of JetSurF 2.0 (HCCOH, whose card cannot be read). The
separate count, from the compositions and coefficients that Cantera reads, finds the same 113 lines and no other.

## Thermo data

Only the species that the mechanism uses, each on its card's own temperature ranges. Cells: VERIFIED / REFUTED. "Continuity"
asks whether cp, h and s of the two polynomials can be equal at Tmid for some coefficients that round to the printed ones.

<!-- table thermo -->
| Mechanism | species | without thermo data | continuity | cp > 0 | cp/R >= 5/2 as printed | cp/R >= 5/2 within digits | g/RT jump > 0.001 | largest g/RT jump |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 10 | 0 | 7 / 3 | 10 / 0 | 10 / 0 | 10 / 0 | 0 | 5.13e-06 (h2o) |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 15 | 0 | 9 / 6 | 15 / 0 | 15 / 0 | 15 / 0 | 1 | 0.0364 (OH*) |
| Galway syngas/NOx 2017 (Zhang et al.) | 44 | 0 | 42 / 2 | 44 / 0 | 43 / 1 | 43 / 1 | 1 | 0.0364 (OHV) |
| San Diego mechanism | 59 | 0 | 32 / 27 | 59 / 0 | 58 / 1 | 59 / 0 | 7 | 0.00753 (OC3H5OOH) |
| FFCM-1 | 38 | 0 | 36 / 2 | 38 / 0 | 37 / 1 | 37 / 1 | 0 | 9.11e-07 (CH3CHO) |
| GRI-Mech 3.0 | 53 | 0 | 33 / 20 | 53 / 0 | 51 / 2 | 52 / 1 | 0 | 5.5e-06 (C3H8) |
| LLNL ethanol (Marinov) | 57 | 0 | 25 / 32 | 57 / 0 | 57 / 0 | 57 / 0 | 0 | 0.000335 (nc3h7) |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 70 | 0 | 52 / 18 | 70 / 0 | 69 / 1 | 69 / 1 | 0 | 1.73e-05 (On-C4H8) |
| JetSurF 2.0 | 347 | 1 | 58 / 289 | 347 / 0 | 346 / 1 | 347 / 0 | 24 | 3.22 (CH3CHCHCHO) |
| LLNL n-heptane 3.1 | 654 | 0 | 17 / 637 | 654 / 0 | 653 / 1 | 653 / 1 | 0 | 0.000151 (IC3H5CHO) |
| AramcoMech 3.0 | 581 | 0 | 82 / 499 | 581 / 0 | 579 / 2 | 579 / 2 | 0 | 0.000315 (C4H3-I) |
| LLNL iso-octane 3 | 874 | 0 | 18 / 856 | 874 / 0 | 873 / 1 | 873 / 1 | 1 | 0.689 (EC6H13O2) |
| CRECK C1-C16 high temperature | 368 | 0 | 368 / 0 | 368 / 0 | 363 / 5 | 363 / 5 | 0 | 1.2e-06 (RTETRAOO) |
<!-- end -->

REFUTED for continuity says only that the printed digits do not allow it. So the size of the jump in g/RT is printed too. It is above
0.001 for 34 of the 3170 cards. A jump of 0.001 in one species with coefficient 1 changes an equilibrium constant by 0.1 %. In JetSurF 2.0
four species jump by more than 0.1: CH3CHCHCHO (3.2), C2H3CHOCH2 (2.3), C4H5-2 (1.1) and C4H6-2 (0.73). A jump of 3.22 is a
factor of 25 in Kc at Tmid if the net coefficient of the species is 1 and no other species of the reaction jumps there. With a net coefficient of 2 it
is a factor of 626, and jumps of several species can add up or cancel. In LLNL iso-octane one species does: EC6H13O2 (0.689; line 2987 of its thermo file). There cp and h
join and only the entropy jumps, by 0.689 R. Inferred: that is close to ln 2 = 0.693, so a factor 2 for symmetry or optical
isomers may have been applied to one of the two polynomials. The n-heptane file has the same card but does not use the species.

cp/R >= 5/2 is the value of a classical atom without electronic excitation. The species below it are mostly the atoms H, N and
C, whose cards print values such as 2.4999, and AR and HE in CRECK. Two are molecules: C2H5CHCO in AramcoMech 3.0 and CH3OCHO
in CRECK (line 239 of its thermo file). The CRECK card gives cp/R = 0.64 at 300 K and 2.6 at 500 K, where the AramcoMech card
of the same name gives 7.8 and 11.0. The files of the CRECK group for plastics print another card, with cp/R = 7.5 at 300 K
([survey-sources.md](survey-sources.md)). For the GRI data see [gri30-thermo.md](gri30-thermo.md).

## Explicit reverse rates against thermodynamics

We analysed five mechanisms that give reverse rates themselves, as REV lines or as pairs of `=>` lines. A sixth, JetSurF 2.0, has one such pair (below). `chemcert.balance` asks if kf/kr
agrees within a factor 2 with *some* thermodynamic data, at every T, or at least at one T, in 500-2000 K. The number after
the verdict is the smallest factor for which that is possible.

<!-- table balance -->
| Mechanism | lines | tested | as entries | at every T, as printed | at some T, as printed | at every T, within digits | at some T, within digits |
| --- | --- | --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 21 | 19 | 17 | VERIFIED, 1.04 | VERIFIED, 1.03 | VERIFIED, 1 | VERIFIED, 1 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 505 | 50 | 25 | REFUTED, 7.21e+04 | REFUTED, 17.5 | REFUTED, 7.16e+04 | REFUTED, 17.4 |
| LLNL n-heptane 3.1 | 2827 | 2019 | 2014 | REFUTED, 1.09e+13 | REFUTED, 1.57e+10 | REFUTED, 1.04e+13 | REFUTED, 1.5e+10 |
| LLNL iso-octane 3 | 3796 | 3068 | 3063 | REFUTED, 1.09e+13 | REFUTED, 1.57e+10 | REFUTED, 1.07e+13 | REFUTED, 1.55e+10 |
| CRECK C1-C16 high temperature | 14462 | 1065 | 528 | REFUTED, 17.2 | REFUTED, 3.15 | REFUTED, 17.1 | REFUTED, 3.12 |
<!-- end -->

REFUTED says that no choice of thermo data makes all these pairs agree within a factor 2, not which reaction is the cause.
The iso-octane and n-heptane files share their C0-C7 part. [detailed-balance.md](detailed-balance.md) looks at n-heptane
line by line, and counts: At 1000 K, whatever thermo data one takes, at least 196 of the 2014 tested entries of LLNL n-heptane have kf/kr off by more
than a factor 2, also if the printed digits may vary. At a factor 10 it is 80 (79 if they may vary), at a factor 1000 it is 11 (11).
That is one mechanism at one temperature; it counts ratios and names no culprits
([how](detailed-balance.md#how-many-entries-are-off)). JetSurF 2.0 has one pair of `=>` lines (3447 and 3448). It is left out: the file needs `--skip-unreadable`,
which the balance program does not have.

## The largest ratios, 500-2000 K

`f` is the line as written, `r` its reverse. PLOG lines are in the section above, not here. The marks in brackets say what
was known. They are given for AramcoMech and FFCM-1 only, and explained [below](#which-of-these-were-known).
[author-table.md](author-table.md) lists every single direction above 10 k_lim on this range, with its lines in both files.

<!-- table findings -->
| Mechanism | direction | line | class | k/k_lim at least | at T (K) |
| --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | none |  |  |  |  |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | `OH+OH*=>2 OH` | 180f | forward | 2.04 | 500 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | `H2O+OH*=>H2O+OH` | 177f | forward | 1.89 | 500 |
| Galway syngas/NOx 2017 (Zhang et al.) | `H+N2H3=>2 NH2` | 666r | reverse from thermo | 94.8 | 500 |
| Galway syngas/NOx 2017 (Zhang et al.) | `NO+NO3=>2 NO2` | 450r | reverse from thermo | 4.46 | 500 |
| Galway syngas/NOx 2017 (Zhang et al.) | `OH+OHV=>2 OH` | 211f | forward | 2.04 | 500 |
| Galway syngas/NOx 2017 (Zhang et al.) | `H2O+OHV=>H2O+OH` | 208f | forward | 1.89 | 500 |
| San Diego mechanism | `C2H3+C2H5=>2 C2H4` | 161r | reverse from thermo | 254 | 500 |
| San Diego mechanism | `2 C2H5(+M)=>C4H10(+M)` | 358r | high-pressure limit | 9.15 | 500 |
| FFCM-1 [their list] | `H2O+OH*=>H2O+OH` | 451f | forward | 1.88 | 500 |
| GRI-Mech 3.0 | `H2O2+OH=>H2O+HO2` | 159f + 161f | forward | 4.01 | 2000 |
| GRI-Mech 3.0 | `C2H+OH=>C2H2+O` | 47r | reverse from thermo | 2.47 | 500 |
| GRI-Mech 3.0 | `CH2+H(+M)=>CH3(+M)` | 78f | high-pressure limit | 1.1 | 500 |
| LLNL ethanol (Marinov) | `c2h+oh=>c2h2+o` | 320r | reverse from thermo | 7.28e+04 | 500 |
| LLNL ethanol (Marinov) | `c2h+ch4=>c2h2+ch3` | 321r | reverse from thermo | 44.7 | 500 |
| LLNL ethanol (Marinov) | `c2h3+ch3=>c3h6` | 308f | forward | 10.6 | 528 |
| LLNL ethanol (Marinov) | `c2h5+oh(+M)=>c2h5oh(+M)` | 211r | high-pressure limit | 3.45 | 817 |
| LLNL ethanol (Marinov) | `ch2+co(+M)=>ch2co(+M)` | 355r | high-pressure limit | 2.72 | 500 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | `CH3+H(+M)=>CH4(+M)` | 611r | high-pressure limit | 3.57e+23 | 500 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | `C3H2+HCO=>C4H2+OH` | 924r | reverse from thermo | 6.52e+16 | 500 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | `C3H2+H=>C3H+H2` | 1235r | reverse from thermo | 8.11e+12 | 500 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | `C2O+H=>CH+CO` | 1220r | reverse from thermo | 3.11e+10 | 500 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | `CH2+OH=>CH+H2O` | 498r | reverse from thermo | 7.72e+05 | 500 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | `2 C2H3=>C4H6` | 928r | reverse from thermo | 4.4e+05 | 500 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | and 20 more |  |  |  |  |
| JetSurF 2.0 | `HO2+SXC5H11=>NC5H12+O2` | 2187r | reverse from thermo | 1.06e+12 | 500 |
| JetSurF 2.0 | `H2O2+SXC5H11=>HO2+NC5H12` | 2190r | reverse from thermo | 1.5e+08 | 500 |
| JetSurF 2.0 | `OH+SXC5H11=>NC5H12+O` | 2196r | reverse from thermo | 7.41e+06 | 500 |
| JetSurF 2.0 | `H2+SXC5H11=>H+NC5H12` | 2193r | reverse from thermo | 3.96e+05 | 500 |
| JetSurF 2.0 | `CH4+SXC5H11=>CH3+NC5H12` | 2199r | reverse from thermo | 1.86e+03 | 500 |
| JetSurF 2.0 | `H2O+SXC5H11=>NC5H12+OH` | 2184r | reverse from thermo | 53.3 | 500 |
| JetSurF 2.0 | and 14 more |  |  |  |  |
| LLNL n-heptane 3.1 | `CH3+NC3H7(+M)=>C4H10(+M)` | 1589r | high-pressure limit | 5.6e+03 | 500 |
| LLNL n-heptane 3.1 | `C2H+H(+M)=>C2H2(+M)` | 765f | high-pressure limit | 176 | 500 |
| LLNL n-heptane 3.1 | `CH3+CH3O(+M)=>CH3OCH3(+M)` | 948r | high-pressure limit | 65.4 | 500 |
| LLNL n-heptane 3.1 | `2 C2H5(+M)=>C4H10(+M)` | 1585r | high-pressure limit | 27.5 | 500 |
| LLNL n-heptane 3.1 | `OCHO+OH=>HO2CHO` | 247r | explicit reverse | 16.6 | 500 |
| LLNL n-heptane 3.1 | `OH+SC4H9O=>SC4H9O2H` | 2035r | explicit reverse | 11.4 | 500 |
| LLNL n-heptane 3.1 | and 21 more |  |  |  |  |
| AramcoMech 3.0 [their list] | `C4H612+OH=>C4H63,1-2OH` | 4974r | reverse from thermo | 8.28e+05 | 500 |
| AramcoMech 3.0 [their list] | `2 C3H5-S=>C6H10D24` | 6619r | reverse from thermo | 1.74e+03 | 500 |
| AramcoMech 3.0 [their list] | `C8H131-5,3,TAO+OH=>C8H131-5,3,TA+HO2` | 6620r | reverse from thermo | 425 | 2000 |
| AramcoMech 3.0 [their list; Table 1, row 6] | `C2H+H(+M)=>C2H2(+M)` | 1397f | high-pressure limit | 176 | 500 |
| AramcoMech 3.0 [their list] | `O-OC6H5OJ+OH=>C6H5O+HO2` | 6716r | reverse from thermo | 152 | 500 |
| AramcoMech 3.0 [their list] | `H+HCCOH=>SC2H2OH` | 5141r | reverse from thermo | 134 | 500 |
| AramcoMech 3.0 | and 20 more |  |  |  |  |
| LLNL iso-octane 3 | `CH3+NC3H7(+M)=>C4H10(+M)` | 1631r | high-pressure limit | 5.6e+03 | 500 |
| LLNL iso-octane 3 | `C2H+H(+M)=>C2H2(+M)` | 807f | high-pressure limit | 176 | 500 |
| LLNL iso-octane 3 | `CH3+CH3O(+M)=>CH3OCH3(+M)` | 990r | high-pressure limit | 65.4 | 500 |
| LLNL iso-octane 3 | `2 C2H5(+M)=>C4H10(+M)` | 1627r | high-pressure limit | 27.5 | 500 |
| LLNL iso-octane 3 | `BC8H17O+OH=>BC8H17O2H` | 7394r | explicit reverse | 21.6 | 500 |
| LLNL iso-octane 3 | `OCHO+OH=>HO2CHO` | 289r | explicit reverse | 16.6 | 500 |
| LLNL iso-octane 3 | and 33 more |  |  |  |  |
| CRECK C1-C16 high temperature | `CH2CHO+HCO=>CHOCH2CHO` | 7410r | reverse from thermo | 397 | 500 |
| CRECK C1-C16 high temperature | `C18H10+OH=>C18H9+H2O` | 24180f | forward | 143 | 2000 |
| CRECK C1-C16 high temperature | `CH3O+HO2=>CH3OH+O2` | 405r | reverse from thermo | 14.9 | 500 |
| CRECK C1-C16 high temperature | `CH3C6H4+HO2=>C7H8+O2` | 19863r | reverse from thermo | 10.3 | 500 |
| CRECK C1-C16 high temperature | `C6H4OH+O2=>OOC6H4OH` | 19443f | forward | 2.81 | 500 |
| CRECK C1-C16 high temperature | `CH3+NC3H7(+M)=>NC4H10(+M)` | 2197r | high-pressure limit | 1.69 | 547 |
| CRECK C1-C16 high temperature | and 4 more |  |  |  |  |
<!-- end -->

## Mechanism by mechanism

Energies are printed as in the file. dH is the reaction enthalpy at 500 K of the line as written, from the file's own thermo
cards. Everything marked "inferred" is our reading, not a proved statement. Many large ratios have one pattern in common: the
line is endothermic as written and its printed activation energy is far below dH. Then the reverse often gets a negative
activation energy. The condition is on the local slope: with concentrations in the units of Kc it is E + b R T - dH + dnu R T, where dnu is the
change in the number of molecules, and it must be below 0. For every line named below as having an activation energy below dH it is below 0 at 500 and at 1000 K
(floats), except line 611 of DLR, where it is about 0 and the A is the cause. That is a statement about kf and the cards together. Chen et al. (2017) and Yalamanchi et al. (2020)
name a mismatch of the two as a cause before us.

**LLNL hydrogen.** Nothing above the limit, on either range. With the best possible thermo data, all tested reverse rates agree with thermodynamics
within a factor 1.04 on 500-2000 K (table above). Against the file's own thermo data the largest factor on 500-2000 K is 1.12, at 500 K (it is 1.12 at 512 K too), and the
largest on 300-2500 K is 1.155, at 300 K (floats at every 1 K; [detailed-balance.md](detailed-balance.md)).

**Galway hydrogen/syngas 2013.** The two findings are quenching of OH* (lines 180 and 177), 2.04 and 1.89 times the limit at
500 K. For 180f, F = 2 is not shown to hold for every set of numbers within the printed digits. Collisions of an excited radical can be faster than the
Lennard-Jones model says, so a factor of 2 here is weak evidence of anything.

**Galway syngas/NOx 2017.** Line 666, `NH2+NH2<=>N2H3+H 1.2E12 -0.03 10084` (cal/mol), has dH = 16.9 kcal/mol; its reverse
is 94.8 times the limit at 500 K. Line 450, `9.6E09 0.73 20900`, has dH = 26.8 kcal/mol; its reverse NO+NO3=>2 NO2 is 4.46
times the limit. Inferred: both activation energies are below the endothermicity by about 6 kcal/mol, which is enough to
explain the ratios. The OH* quenching lines are those of the 2013 file.

**San Diego.** Line 161, `2 C2H4<=>C2H3+C2H5 5.010e+14 0.000 64700.05`, has dH = 75.2 kcal/mol; the reverse is 254 times the
limit at 500 K. Line 358, C4H10(+M)=2 C2H5(+M), high-pressure limit `2.720e+15 0.000 75609.94` with dH = 86.7 kcal/mol; the
reverse is 9.15 times the limit. The n-heptane file has the same A and b in its line 1585; its E, `7.561E+04`, is
this one rounded to four digits and differs by 0.06 cal/mol.

**FFCM-1.** One finding: quenching of OH* by water (451f), 1.88 times the limit. For AramcoMech 1.3 this reaction was
published as above the limit ([below](#which-of-these-were-known)).

**GRI-Mech 3.0.** Known from [collision-limit.md](collision-limit.md): H2O2+OH (159 and 161 together) 4.0 at 2000 K, and the
reverse of line 47 2.47 at 500 K.

**LLNL ethanol.** Line 320, c2h2+o=c2h+oh, `3.16E+15 -0.6 15000.0`, has dH = 30.5 kcal/mol; the reverse is 7.28e4 times the
limit at 500 K. Line 321, `1.81E+11 0.0 17289.0`, has dH = 27.6 kcal/mol; the reverse is 44.7 times the limit. Inferred, for
both line 320 and line 321: again the activation energy is below dH. Line 308, c2h3+ch3=c3h6, `4.46E+56 -13.0 13865.0`,
is 10.6 times the limit at 528 K. Our guess: with such an exponent this is a fit at one pressure over a limited range of T. We did not look for its source.

**DLR C1-C4.** The largest ratios of the survey. Energies are in kJ/mol, as the file declares.
- Line 611, `CH4(+M)=CH3+H(+M)`, high-pressure limit `1.445E+40 0.000 439.000`: the reverse is 3.57e23 times the limit.
  The A agrees to its four printed digits with that of k_inf in Baulch et al. (1994, unchanged in 2005), 2.4e16 1/s, times Avogadro's
  number (1.4453e40). The other
  numbers of its three lines agree with both editions. Inferred: a conversion from molecules to moles was applied to a first-order constant,
  which should not get it. With 2.4e16 in a scratch copy the reverse is at most 0.60 times the limit. Our estimate, in
  floating point: the effective k as printed is about 1.6 times larger than with 2.4e16 at 1 atm, and more at higher
  pressure (1000-2000 K). We did not compute a flame. Details: [survey-sources.md](survey-sources.md).
- Lines 924, 1235, 1220 and 498 have dH = 195, 149, 120 and 75 kJ/mol, but printed activation energies of -1.7, 4.2, 0 and
  0 kJ/mol. Their reverses are between 7.7e5 and 6.5e16 times the limit at 500 K. Inferred: for 924 and 1235 the C3H2 card
  matters. It gives a heat of formation of 651 kJ/mol; AramcoMech 3.0 has the same value, the other files 526 to 542. The
  name may stand for another isomer.
- Line 928, C4H6=2 C2H3, `4.030E+19 -1.000 411.000`, has dH = 484 kJ/mol; the reverse is 4.4e5 times the limit.
- Line 433, H+O2(+M), high-pressure limit `1.746E+17 0 0`: 381 times the limit, as printed and without thermo data.
- Its 25 pairs of `=>` lines need a factor 7.2e4 to agree with any thermo data.

**JetSurF 2.0.** The six largest ratios, up to 1.06e12, are all reverses of lines that are written as abstractions from n-pentane and
form SXC5H11; the direction above the limit consumes SXC5H11. Inferred: the
SXC5H11 card (line 635 of the thermo file) gives a heat of formation of 173.5 kJ/mol, against 57.8 for PXC5H11 and 46.7 for
S2XC5H11 in the same file. See [collision-limit.md](collision-limit.md).

**LLNL n-heptane 3.1.** Line 1589, `C4H10(+M)<=>NC3H7+CH3(+M) 4.280E+14 0.000 6.990E+04`, has dH = 89.2 kcal/mol; the
high-pressure reverse is 5600 times the limit at 500 K. Line 765, `C2H+H(+M)<=>C2H2(+M) 1.000E+17 0 0`, is 176 times the limit
as printed, without thermo data. Among the printed reverse rates the largest are OH + alkoxy => hydroperoxide, 6 to 16.6 times
the limit at 500 K, for example line 247 with `REV/ 3.856E+08 1.532 -6.372E+03 /`.

**AramcoMech 3.0.** Its PLOG lines are in their own sections, above and below.
- Line 4974, `C4H63,1-2OH<=>C4H612+OH 7.035E+16 -1.012 3.607E+04` (cal/mol), has dH = 60.1 kcal/mol; the reverse is 8.28e5
  times the limit at 500 K. The next line, 4975, is a similar reaction with an activation energy of 1.06E+05.
- Line 6619, `C6H10D24<=>C3H5-S+C3H5-S 2.5E+15 0 9.95E+04`, has dH = 116 kcal/mol; the reverse is 1740 times the limit.
  Line 6594 prints the same three numbers with dH = 113 kcal/mol.
- Line 6620 is 36 kcal/mol exothermic at 2000 K, with an entropy change of -157 J/(mol K) although it has two molecules on
  each side; the reverse is 425 times the limit at 2000 K. Inferred: this points to the cards of the two C8 species.
- Line 1397, C2H+H(+M), prints the same high-pressure rate as line 765 of n-heptane. Yalamanchi et al. (2020) list this
  reaction for AramcoMech 1.3.

**LLNL iso-octane 3.** Its four largest ratios are the lines it shares with n-heptane (1631, 807, 990, 1627 here; 1589, 765,
948, 1585 there). The printed reverse rates above the limit are again mostly OH + alkoxy => hydroperoxide, up to 21.6 times at
500 K: line 7394, BC8H17O2H, `REV/ 1.462E+07 1.969 -7.862E+03 /`. Lines 6793 and 6795 are 10.01 times the limit; F = 10 is
not shown to hold for every set of numbers within the printed digits. 124 directions could not be tested because 28 species have no usable transport entry:
122 because 27 species have none, and 2 because the line of IC5H7O cannot be read.

**CRECK C1-C16.** Most of it cannot be tested in both directions: 13007 lines are one-way, many of them lumped steps.
- Line 7410, `CHOCH2CHO=HCO+CH2CHO 1.0000e+16 0.000 78000.00` (cal/mol), has dH = 91.1 kcal/mol; the reverse is 397 times the
  limit at 500 K. Line 7412 prints the same three numbers for the products HCO+CH3CO, with dH = 85.4 kcal/mol: 1.1 times.
- Line 24180, `OH+C18H10=>H2O+C18H9 4.2000e+10 2.000 2267.44`, is 143 times the limit at 2000 K, as printed and without thermo
  data. The same reaction of C12H8, C14H10 and C16H10 (lines 24168, 24172, 24176) has the same exponent and activation energy
  with A = 6.39e+06, 7.988e+06 and 1.118e+07; the A of line 24180 is 3800 to 6600 times larger. All 13 files of the group's
  repository that have the line print the same A. 44 species take an H atom from both C16H10 and C18H10, and for 42 of them
  the two lines have identical numbers; only H and OH differ. Inferred: something may differ from what was intended in this
  line. We found no source for the A, and the cause is open: [survey-sources.md](survey-sources.md).
- Line 405, `O2+CH3OH=HO2+CH3O 3.5800e+04 2.270 42764.50`, has dH = 56.4 kcal/mol, and line 19863, `O2+C7H8=HO2+CH3C6H4
  1.6720e+06 2.361 53670.69`, has dH = 65.7 kcal/mol. Their reverses are 14.9 and 10.3 times the limit at 500 K. Inferred: again
  activation energies below dH.
- Line 19443, `O2+C6H4OH=>OOC6H4OH 3.2100e+132 -38.080 33960.00`, is 2.8 times the limit at 500 K. Our guess: a fit at
  one pressure. Line 19885, `O2+CH3C6H4=>O2C6H4CH3`, prints the same three numbers, but there a PLOG table
  replaces them.
- Line 19885 with its PLOG table is 30.9 times the limit at 500 K and 0.1 atm. At 0.01, 1, 10 and 100 atm the ratio at 500 K is
  7.6, 2.5, 3.6e-5 and 7.3e-7 (floating point). So the printed rate at 500 K falls by a factor of about 7e4 from 1 to 10 atm.
  The source of the line is not established; a candidate paper gives rates for 800-2400 K
  ([survey-sources.md](survey-sources.md#5-for-which-temperatures-were-four-plog-lines-fitted)).
- Its 528 entries of explicit reverse rates need a factor 17.2 to agree with any thermo data at every T.

## The wider range, 300-2500 K

Many rates are not meant for 300 K, so a finding here says less. The files do not state a range for most lines, and for none
of the PLOG lines named below.

<!-- table collision 300-2500 -->
| Mechanism | forward | explicit reverse | reverse from thermo | PLOG, at any P | high-pressure limit | not tested | of these, for the thermo range | REFUTED not shown to hold within the digits |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 0 / 0 / 0 / 0 of 13 | 0 / 0 / 0 / 0 of 13 | - | - | 0 / 0 / 0 / 0 of 2 | 10 | 0 | 0 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 4 / 2 / 0 / 0 of 32 | - | 0 / 0 / 0 / 0 of 30 | - | 0 / 0 / 0 / 0 of 3 | 22 | 0 | 0 |
| Galway syngas/NOx 2017 (Zhang et al.) | 4 / 2 / 0 / 0 of 208 | - | 3 / 2 / 2 / 2 of 199 | 0 / 0 / 0 / 0 of 4 | 0 / 0 / 0 / 0 of 12 | 63 | 0 | 0 |
| San Diego mechanism | 1 / 1 / 1 / 1 of 217 | - | 5 / 4 / 1 / 1 of 203 | - | 3 / 3 / 2 / 1 of 23 | 93 | 0 | 0 |
| FFCM-1 | 4 / 1 / 0 / 0 of 243 | - | 0 / 0 / 0 / 0 of 228 | - | 0 / 0 / 0 / 0 of 29 | 68 | 0 | 0 |
| GRI-Mech 3.0 | 2 / 1 / 1 / 0 of 273 | - | 1 / 1 / 1 / 0 of 256 | - | 1 / 0 / 0 / 0 of 29 | 86 | 0 | 0 |
| LLNL ethanol (Marinov) | 3 / 1 / 1 / 0 of 318 | - | 2 / 2 / 2 / 2 of 283 | - | 3 / 3 / 2 / 2 of 30 | 122 | 0 | 2 / 0 / 1 / 0 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 13 / 6 / 3 / 0 of 413 | - | 24 / 21 / 16 / 13 of 389 | - | 3 / 3 / 2 / 2 of 14 | 178 | 0 | 2 / 0 / 3 / 0 |
| JetSurF 2.0 | 8 / 3 / 0 / 0 of 1545 | - | 13 / 11 / 10 / 8 of 1309 | - | 4 / 4 / 4 / 3 of 262 | 1198 | 19 | 1 / 0 / 0 / 0 |
| LLNL n-heptane 3.1 | 3 / 2 / 1 / 0 of 1864 | 25 / 21 / 16 / 11 of 1866 | 0 / 0 / 0 / 0 of 50 | - | 6 / 5 / 5 / 5 of 34 | 1830 | 0 | 0 |
| AramcoMech 3.0 | 18 / 9 / 1 / 0 of 2037 | - | 24 / 19 / 13 / 10 of 1653 | 13 / 13 / 8 / 4 of 482 | 4 / 4 / 2 / 2 of 54 | 1743 | 145 | 0 |
| LLNL iso-octane 3 | 3 / 2 / 1 / 0 of 2413 | 37 / 33 / 29 / 19 of 2715 | 0 / 0 / 0 / 0 of 24 | - | 6 / 5 / 5 / 5 of 32 | 2398 | 0 | 0 |
| CRECK C1-C16 high temperature | 8 / 5 / 1 / 1 of 11138 | - | 13 / 12 / 7 / 3 of 707 | 5 / 3 / 1 / 1 of 208 | 5 / 3 / 2 / 1 of 38 | 16777 | 0 | 0 |
<!-- end -->

Not tested, by reason:

<!-- table not tested 300-2500 -->
| Mechanism | one reactant | third body | 3 or more reactants | no reverse (=>) | thermo range | transport entries differ | no transport data | A = 0 | no thermo data | other rate form | a transport line cannot be read | all |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 2 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 10 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 6 | 12 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 22 |
| Galway syngas/NOx 2017 (Zhang et al.) | 24 | 30 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 63 |
| San Diego mechanism | 41 | 30 | 22 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 93 |
| FFCM-1 | 33 | 11 | 11 | 13 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 68 |
| GRI-Mech 3.0 | 30 | 24 | 16 | 16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 86 |
| LLNL ethanol (Marinov) | 51 | 32 | 39 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 122 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 73 | 36 | 6 | 63 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 178 |
| JetSurF 2.0 | 911 | 21 | 82 | 76 | 19 | 86 | 0 | 0 | 3 | 0 | 0 | 1198 |
| LLNL n-heptane 3.1 | 1112 | 22 | 343 | 176 | 0 | 100 | 0 | 77 | 0 | 0 | 0 | 1830 |
| AramcoMech 3.0 | 1181 | 20 | 15 | 334 | 145 | 48 | 0 | 0 | 0 | 0 | 0 | 1743 |
| LLNL iso-octane 3 | 1388 | 22 | 489 | 0 | 0 | 196 | 122 | 179 | 0 | 0 | 2 | 2398 |
| CRECK C1-C16 high temperature | 959 | 23 | 5 | 13007 | 0 | 2783 | 0 | 0 | 0 | 0 | 0 | 16777 |
<!-- end -->

Sums over a pair:

<!-- table total 300-2500 -->
| Mechanism | complete | complete for P -> 0 | with high-pressure limits | incomplete | no k_lim | only channels left out |
| --- | --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 0 / 0 / 0 / 0 of 19 | 0 / 0 / 0 / 0 of 3 | 0 / 0 / 0 / 0 of 2 | - | 0 | 3 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 4 / 2 / 0 / 0 of 44 | 0 / 0 / 0 / 0 of 3 | 0 / 0 / 0 / 0 of 3 | - | 1 | 5 |
| Galway syngas/NOx 2017 (Zhang et al.) | 7 / 4 / 2 / 2 of 239 | 0 / 0 / 0 / 0 of 17 | 0 / 0 / 0 / 0 of 12 | - | 0 | 6 |
| San Diego mechanism | 7 / 5 / 2 / 2 of 266 | 0 / 0 / 0 / 0 of 24 | 3 / 3 / 2 / 1 of 22 | - | 0 | 9 |
| FFCM-1 | 5 / 1 / 0 / 0 of 260 | 0 / 0 / 0 / 0 of 29 | 1 / 0 / 0 / 0 of 27 | - | 0 | 3 |
| GRI-Mech 3.0 | 3 / 2 / 2 / 0 of 297 | 0 / 0 / 0 / 0 of 36 | 1 / 0 / 0 / 0 of 28 | - | 0 | 4 |
| LLNL ethanol (Marinov) | 4 / 3 / 3 / 2 of 359 | 0 / 0 / 0 / 0 of 35 | 3 / 3 / 2 / 2 of 27 | - | 0 | 6 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 34 / 25 / 18 / 12 of 509 | 0 / 0 / 0 / 0 of 16 | 3 / 3 / 2 / 2 of 13 | 0 / 0 / 0 / 0 of 8 | 0 | 5 |
| JetSurF 2.0 | 26 / 14 / 10 / 8 of 1591 | 0 / 0 / 0 / 0 of 149 | 4 / 4 / 4 / 3 of 237 | 1 / 0 / 0 / 0 of 6 | 38 | 106 |
| LLNL n-heptane 3.1 | 29 / 23 / 17 / 11 of 2602 | 0 / 0 / 0 / 0 of 28 | 6 / 5 / 5 / 5 of 33 | - | 77 | 15 |
| AramcoMech 3.0 | 46 / 32 / 17 / 10 of 2668 | 1 / 0 / 0 / 0 of 40 | 5 / 4 / 2 / 2 of 48 | 4 / 4 / 3 / 2 of 34 | 33 | 89 |
| LLNL iso-octane 3 | 41 / 35 / 30 / 19 of 3518 | 0 / 0 / 0 / 0 of 28 | 6 / 5 / 5 / 5 of 31 | - | 238 | 13 |
| CRECK C1-C16 high temperature | 29 / 20 / 9 / 5 of 7271 | 0 / 0 / 0 / 0 of 32 | 5 / 3 / 2 / 1 of 36 | - | 1585 | 14 |
<!-- end -->

### PLOG rates on the wider range

PLOG lines above F = 10, at the pressure with the largest ratio (marks in brackets: see [below](#which-of-these-were-known)):

<!-- table findings PLOG 300-2500 -->
| Mechanism | direction | line | k/k_lim at least | at T (K) | at P (atm) |
| --- | --- | --- | --- | --- | --- |
| AramcoMech 3.0 [their list] | `C4H71-3+HO2=>C4H71-3OOH` | 4741f | 3.02e+06 | 300 | 0.01 |
| AramcoMech 3.0 [their list] | `C4H71-3+CH3O2=>C4H71-3OOCH3` | 4786f | 1.11e+06 | 300 | 0.01 |
| AramcoMech 3.0 [their list] | `C4H71-3+HO2=>C4H72-1OOH` | 4696f | 7.25e+04 | 300 | 0.01 |
| AramcoMech 3.0 [their list] | `C4H71-3+CH3O2=>C4H72-1OOCH3` | 4813f | 2.66e+04 | 300 | 0.01 |
| AramcoMech 3.0 [their list] | `C4H7O2-1+OH=>C4H72-1OOH` | 4723r | 85.5 | 300 | 0.01 |
| AramcoMech 3.0 [their list] | `IC4H6Q2-II+OH=>IQC4H7OHTQ-P` | 5486r | 26 | 300 | 0.01 |
| AramcoMech 3.0 [their list] | `C3H3+H=>C3H4-A` | 3072r | 12.1 | 300 | 1 |
| AramcoMech 3.0 [not in their list] | `C3H6+HO2=>C3H6OOH1-2` | 2029r | 11.8 | 2500 | 0.1 |
| CRECK C1-C16 high temperature | `CH3C6H4+O2=>O2C6H4CH3` | 19885f | 4.6e+07 | 300 | 0.01 |
<!-- end -->

What is proved is the ratio in the table, for the numbers as printed. The ratios at other pressures below are floating
point. Energies are in cal/mol, as in the files.

- **Lines 4741 and 4696**, C4H71-3+HO2 to the two hydroperoxides. The activation energy at 0.01 atm is -22589 and -17896; at
  50 atm it is -2438 and -1971. At 300 K the ratio falls from 3.0e6 and 7.25e4 at 0.01 atm to 2.9 and 2.1 at 50 atm. The
  channels of the same two reactants to other products (4705, 4714, 4750, 4759) have activation energies between 217 and
  1910 at 0.01 atm. The similar allyl reactions C3H5-A+HO2 (2807) and IC4H7+HO2 (4094) both have 1336 there, and neither is
  above F = 10.
- **Lines 4786 and 4813**, the same with CH3O2, repeat n and E of 4741 and 4696 with half the A.
- **Lines 4723 and 5486**, reverse of a dissociation to OH. At 0.01 atm E is 39733 and 32631, against dH of 42.2 and 37.2
  kcal/mol, with n = -7.39 and -9.91. For 4723 the ratio at 300 K falls to 0.01 at 50 atm; for 5486 it is between 11 and 26
  at all pressures.
- **Line 3072**, reverse of C3H4-A=C3H3+H. E is 92.1 against dH of 90.5 kcal/mol, with n = -4.749. The table has only 1 and
  10 atm.
- **Line 2029**, reverse of C3H6OOH1-2=C3H6+HO2, is the only one at high T. At 2500 K the ratio is 0.77, 11.8, 0.005, 1.25
  and 0.13 at 0.01, 0.1, 1, 10 and 100 atm. The entry at 0.1 atm has n = 17.6. The similar lines 2041 and 2053 have n = 27.5
  and 27.8 at 0.01 atm.
- **CRECK line 19885**. The entries go from `1.13e90 -27.98 -1890` at 0.01 atm to `1.47e184 -50.24 92040` at 100 atm. At 300
  K the ratio is 4.6e7 at 0.01 atm, 1.2e5 at 0.1 atm and 0.1 at 1 atm. The line is one-way; its reverse is line 19892.

Inferred: except for line 2029, a negative E or a large negative n makes the rate at low pressure grow steeply as T falls,
so these may be fits used below the range they were made for. That would fit with AramcoMech having no PLOG finding above F
= 10 on 500-2000 K. We did not establish it. We looked for the sources of lines 4741, 4696, 2029 and 19885 and confirmed none.
For 19885 a candidate paper gives rates for 800-2400 K, which would support this reading; for the others we found no range
([survey-sources.md](survey-sources.md#5-for-which-temperatures-were-four-plog-lines-fitted)). For line 2029 the jumps between
neighbouring pressures look like a property of the fits and not of the reaction; that too is only our reading.

## Which of these were known

Two papers screened published mechanisms before us. Chen et al. (2017) name no model and no reaction, so we can match nothing
with theirs. Yalamanchi et al. (2020) report one or more rates above the limit in AramcoMech 1.3, 2.0 and 3.0 and in FFCM-1.
Their Table 1 names 11 directions in version 1.3. Their Supporting Information lists those above the limit in 2.0, 3.0 and
FFCM-1. The marks in the tables of largest ratios, for AramcoMech 3.0 and FFCM-1 only, say:

- **their list**: the direction is in the list they printed for the same mechanism. For a direction of several lines, at least
  one line is. "Table 1, row N" is added if the reaction is also in their Table 1, for AramcoMech 1.3.
- **not in their list**: no more than that.

Two things are kept apart below: *their list*, which they printed, and *their method as we implemented it*, our own program.

**Their printed lists.** The source is the Supporting Information of Yalamanchi, Tingas, Im and Sarathy (2020), Int. J. Chem.
Kinet. 52:599-610, doi 10.1002/kin.21373 (`kin21373-sup-0001-suppmat.rar`, read on 2026-12-28). It is not in this repository,
and we do not reproduce the rates in the lists, or the temperatures and pressures given for a direction. The archive has seven
files: the modified AramcoMech 1.3 (a Cantera file, and reactions, thermo and transport for CHEMKIN) and the three lists.
There is no list for 1.3, so Table 1 cannot be checked against one. A list has the temperatures (300-2000 K,
every 50 K) at which a direction is above the limit, then k and k_coll at each with three digits, in m3, kmol and s. It
prints no ratio, but k/k_coll can be formed. Forward and reverse are apart, each DUPLICATE line is by itself, and PLOG
rates are given at each printed pressure.

| Mechanism | file dated | directions screened | above the limit | of these PLOG |
|---|---|---|---|---|
| AramcoMech 2.0 | 2018-09-29 | not compared: we do not have this file | 51 | 11 |
| AramcoMech 3.0 | 2018-09-29 | 4524 | 63 | 13 |
| FFCM-1 | 2018-11-29 | 514 | 4 | 0 |

Their reaction numbers count the reactions of the file from 0. With that, all 63 and all 4 equations are those of our files, and
DUPLICATE lines are told apart by the number.

**Their lists against our certified findings**, as directions above the limit at F = 1:

| Mechanism | our range (K) | ours | in both | only in their list | only ours |
|---|---|---|---|---|---|
| FFCM-1 | 500-2000 | 1 | 1 | 3 | 0 |
| FFCM-1 | 300-2500 | 4 | 4 | 0 | 0 |
| AramcoMech 3.0 | 500-2000 | 33 | 33 | 29 | 0 |
| AramcoMech 3.0 | 300-2500 | 59 | 54 | 8 | 5 |

The 63 lines of their list for AramcoMech 3.0 are 62 directions of ours: 6753r and 6755r are DUPLICATE lines of one reaction, which they list one by one and we add.
That direction is among the 33 and the 54, so 33 + 29 = 54 + 8 = 62.

- **Only in their list, 500-2000 K.** For all 3 in FFCM-1 and 25 of the 29 in AramcoMech, our implementation is above the
  limit only below 500 K. The other 4 have a reactant with several transport entries that differ (4768r, 5786f, 5791f,
  6037r), so we do not test them. *(30 December 2026: with the later [rule for such entries](collision-limit.md#transport-entries-that-differ-only-refuted)
  5786f and 5791f are above the limit for every entry, and 6037r, summed with its duplicate 6027r, is at 300 K. 4768r is
  UNKNOWN. The table above does not count them.)*
- **Only in their list, 300-2500 K.** The same 4, and 4 whose thermo data do not cover this range, so that we do not test them
  there (4974r, 5099r, 6224r, 6594r).
- **Only ours, 300-2500 K.** All 5 have their largest ratio at 2500 K, and their grid ends at 2000 K (2029r, 2053r, 5790r,
  5794r, 5943r). On 500-2000 K all 5 are certified as not above the limit. They are not in their list.
- **No difference** comes from the 1/2 for A + A, from temperatures between grid points on the common range, or from PLOG
  between the printed pressures.

So on 500-2000 K every single direction that we find in these two files is in their lists. For the directions we test our answer adds that no other
one is above the limit at a temperature between the samples; for a falloff line that is about the printed kinf(T). Their lists have no sums over a pair.
CH3CO+O in FFCM-1 and IC4H8O+OH in AramcoMech exceed the limit only [in total](#pairs-refuted-only-in-total). So does C2H5+H in FFCM-1, but there the
sum has printed high-pressure constants in it and is not a rate at any pressure.

**Their lists against their method as we implemented it.** The program was written before we had the lists, from the
paper, with the (2,2)* fit and without the 1/2 for A + A as in their public code. It uses floating point, 300-2000 K in steps
of 50 K, the high-pressure limit, PLOG at the printed pressures, and each line by itself.

| Mechanism | their list | our implementation | in both | only in their list | only in our implementation |
|---|---|---|---|---|---|
| FFCM-1 | 4 | 4 | 4 | 0 | 0 |
| AramcoMech 3.0 | 63 | 62 | 62 | 1 | 0 |

For the 4 and the 62, the temperatures and pressures above the limit are the same. k and k_coll agree to 0.5 % and
k/k_coll to 0.8 %, which is the rounding to three digits. So the numbers they screened are those of our files, as far as these
directions show.

- **The one difference** is C4H71-O+OH=>C4H71-3OOH (4768r). It is in their list; with our file it is not above the limit on their grid, at most
  0.81 times k_coll in our implementation. The forward rate and k_coll agree, and Kc differs. Our thermo file says that its
  entry for C4H71-O was refitted on 2018-11-13, after the date of their list. Our guess is that they used an older thermo
  file; we have not seen such a file.
- **An error of ours.** Until we saw the lists, the program left out three reverse directions of AramcoMech 3.0: the PLOG
  lines C4H6+M=A+B+M (5544, 5549, 5559). They count 313 reverse PLOG directions and we had 310; the other five classes agreed.
  With the three added we screen 4524 and no longer 4521. None of the three is above the limit, so the result stayed at 62.
  Our certified check left these three out as well until 2026-12-29, because it took the M for a third body. Now it tests them on
  500-2000 K, and all three are VERIFIED at F = 1 ([ratios](collision-limit.md#plog-rates-at-every-pressure)). On
  300-2500 K they are not tested, because their thermo data do not cover the range.
- **Text and numbers of the paper differ.** The paper labels the collision integral (1,1)*. The k_coll they printed is
  that of the (2,2)* fit, as in their code.

**Their Table 1 against version 3.0.** We do not have version 1.3, so we cannot say which rates changed. All 11 reactions are
in version 3.0 with their rate parameters, and all are tested. A, n and E (cm3, mol, s, cal/mol) are those of our file, for
the line as written. The ratios are our certified lower bounds of the largest k/k_lim. The last column is their method, as we
implemented it, on version 3.0: our own output. Their printed list for 3.0 has the same directions of this table, rows 1 to 7
and 11, and not rows 8 to 10.

| Row | direction | line | A, n, E in 3.0 | 300-2500 K | 500-2000 K | their method: above the limit at |
|---|---|---|---|---|---|---|
| 1 | `OHV+H2O=>OH+H2O` | 608f | 5.93e12, 0.5, -860 | 2.77 at 300 K | 1.89 at 500 K | 300-2000 K |
| 2 | `OHV+OH=>2 OH` | 611f | 6.01e12, 0.5, -764 | 3.08 at 300 K | 2.04 at 500 K | 300-2000 K |
| 3 | `OHV+CO2=>OH+CO2` | 616f | 2.75e12, 0.5, -968 | 1.45 at 300 K | not above 1 | 300-400 K |
| 4 | `OHV+CO=>OH+CO` | 617f | 3.23e12, 0.5, -787 | 1.38 at 300 K | not above 1 | 300-400 K |
| 5 | `CH+CH2O=>H+CH2CO` | 1552f | 9.46e13, 0, -515 | 1.07 at 300 K | not above 1 | 300 K |
| 6 | `C2H+H(+M)=>C2H2(+M)` | 1397f | 1.0e17, 0, 0 (high-pressure) | 190 at 300 K | 176 at 500 K | 300-2000 K |
| 7 | `C2H5+C2H3=>2 C2H4` | 923r | 4.82e14, 0, 71530 | 1.86 at 300 K | not above 1 | 300 K |
| 8 | `PC2H4OH+O2=>O2C2H4OH` | 1646r | 3.9e16, -1.0, 30000 | not above 1 | not above 1 | none |
| 9 | `OCH2OCHO+OH=>HO2CH2OCHO` | 1788r | 4.0e15, 0, 40900 | not above 1 | not above 1 | none |
| 10 | `NC3H7O+OH=>NC3H7O2H` | 2367r | 1.5e16, 0, 42500 | not above 1 | not above 1 | none |
| 11 | `CH2OH+H(+M)=>CH3OH(+M)` | 786r | 7.896e-3, 5.038, 84467.4 (high-pressure) | 196 at 300 K | 1.21 at 500 K | 300-500 K |

"Not above 1" is certified (VERIFIED at F = 1). So 8 of the 11 are still above the limit in version 3.0 on 300-2500 K, and 4 on
500-2000 K. For these 8 the last column agrees with the temperatures that Table 1 gives for 1.3. For rows 8 to 10 the paper
says that later versions updated the thermo data of the species, and that 1.3 complies with the updated data. Table 1 gives
the products of row 1 as H2O+O; we read the O as OH.

We compared these two files only. Some reactions of Table 1 are also among our findings in other mechanisms, for
example OH*+H2O and C2H+H(+M).

## Is the reader right? Comparison with Cantera

We converted every mechanism with Cantera's ck2yaml, on copies, and compared the species list, both sides of every reaction,
the rate constants of the tested directions at 500, 1000 and 2000 K, and sigma and epsilon of the species. Not all of them could be compared: the
transport data of iso-octane, species with several different transport entries and what was taken out of the copies are missing, as listed below the tables.

<!-- table cantera -->
| Mechanism | repairs of the copy | species, ours / Cantera | reactions, ours / Cantera | k compared | directions with another k | largest other difference | unbalanced, Cantera's compositions | other differences |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (Ó Conaire et al.) | 0 | 10 / 10 | 21 / 40 | 96 | 0 | 1e-14 | 0 of 21 | 0 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 2 | 15 / 15 | 48 / 47 | 222 | 0 | 4e-14 | 0 of 47 | 0 |
| Galway syngas/NOx 2017 (Zhang et al.) | 0 | 44 / 44 | 251 / 251 | 1305 | 0 | 4e-14 | 0 of 251 | 0 |
| San Diego mechanism | 0 | 59 / 59 | 271 / 271 | 1347 | 0 | 5e-14 | 0 of 271 | 0 |
| FFCM-1 | 1 | 38 / 38 | 291 / 291 | 1542 | 0 | 6e-14 | 0 of 291 | 0 |
| GRI-Mech 3.0 | 0 | 53 / 53 | 325 / 325 | 1692 | 0 | 4e-14 | 0 of 325 | 0 |
| LLNL ethanol (Marinov) | 2 | 57 / 57 | 383 / 383 | 1932 | 0 | 4e-14 | 0 of 383 | 0 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 0 | 70 / 70 | 505 / 505 | 2496 | 0 | 9e-14 | 0 of 505 | 0 |
| JetSurF 2.0 | 5 | 348 / 347 | 2163 / 2161 | 9438 | 0 | 1e-13 | 0 of 2161 | 5 |
| LLNL n-heptane 3.1 | 9 | 654 / 654 | 2827 / 4846 | 11472 | 0 | 5e-14 | 0 of 2827 | 6 |
| AramcoMech 3.0 | 0 | 581 / 581 | 3037 / 3037 | 11661 | 0 | 1e-13 | 0 of 3037 | 4 |
| LLNL iso-octane 3 | 6 | 874 / 874 | 3796 / 6864 | 15582 | 0 | 1e-13 | 0 of 3796 | 1 |
| CRECK C1-C16 high temperature | 0 | 368 / 368 | 14462 / 14462 | 35700 | 0 | 1e-13 | 113 of 14462 | 24 |
<!-- end -->

For PLOG lines, these are k at the same three temperatures at every printed pressure, between two of them, and
below and above all. Cantera works in floating point, and so does this comparison.

<!-- table cantera PLOG -->
| Mechanism | PLOG lines | directions | k at printed P | between two | below the lowest | above the highest | largest relative difference | directions with another k |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Galway syngas/NOx 2017 (Zhang et al.) | 3 | 6 | 186 | 18 | 18 | 18 | 2e-14 | 0 |
| AramcoMech 3.0 | 504 | 983 | 17385 | 2949 | 2949 | 2949 | 9e-14 | 0 |
| CRECK C1-C16 high temperature | 306 | 575 | 9120 | 1725 | 1725 | 1725 | 8e-14 | 0 |
<!-- end -->

No rate constant differs by more than our tolerance, 1e-9. The largest relative difference is about 1e-13, which is floating-point noise. The differences in
the counts all have a known cause:

- **Reactions.** Cantera turns a line with `REV` into two one-way reactions, so its number is higher for LLNL hydrogen, n-heptane
  and iso-octane. In Galway 2013 the line with `HV` (190) had to be taken out of the copy. In JetSurF 2.0 HCCOH and its two
  reactions (763 and 838) had to be taken out, since neither our reader nor ck2yaml can read its thermo card. So one direction that we test was not compared:
  763f, C2H2+OH=>HCCOH+H, which needs no thermo data. That is why k was compared for 3146 directions of JetSurF and we test 3147.
- **Transport.** For species with several different entries (4 in AramcoMech, 6 in n-heptane, 24 in CRECK) our reader uses none, so
  there is nothing to compare. JetSurF 2.0 has two such
  species. ck2yaml refuses the transport file of iso-octane: line 1713 (IC5H7O) is cut short and 27 other species
  have no entry. We converted it without transport data, so sigma and epsilon were **not** compared for iso-octane.

Repairs of the copies, needed by ck2yaml and not by our reader unless stated:

- Galway 2013: exponents without E, such as `4.8749+04`, in four reaction lines (95, 96, 102, 103), and the `HV` line.
- FFCM-1: ten lines of binary diffusion fits in the transport file (180 to 224) taken out.
- LLNL ethanol: an empty THERMO section (line 24), and ten thermo entries with Tmid equal to the upper limit, none of them used by the mechanism.
- JetSurF 2.0: commas between TROE numbers, HCCOH as above, and the text after `END` in the reaction and transport files.
- LLNL n-heptane and iso-octane: 9 and 6 thermo cards with a phase or line number out of its column. Our reader repairs some of these
  too (`--repair-columns`) and names each in the certificate.

`results/cantera.json` lists every repair by line.

**The numbers field by field.** `compare_fields.py` compares the parameters themselves, for every reaction and both printed directions: A, b and Ea of the
rate, of REV and of LOW; every PLOG row with its pressure; TROE and SRI; every efficiency both ways, the default efficiency and a named collider; DUPLICATE,
reversible or not; the 14 NASA-7 coefficients, their three temperatures and the composition of every species. Over the 13 files these are 361,517
comparisons, 4,210 of them for GRI-Mech 3.0. We found no reader error, and no difference is unexplained. The largest relative difference after unit conversion is
1.7e-15 (floats; allowed: 1e-12). Three kinds of difference have a known cause:

- *NASA Tmid*, 25 species in 12 files (AR in GRI-Mech 3.0): both ranges have the same coefficients, so ck2yaml writes one range and drops Tmid.
- *TROE*, 13 lines of the DLR file: the fourth number, T\*\*, is printed as 0. Cantera leaves its term out with a warning. The printed formula has exp(-0/T) = 1
  there. This is a difference in what the line means, not in what was read.
- *PLOG with M*, 6 lines of AramcoMech: ck2yaml takes M out of the equation.

Not compared: the three numbers on the first line of a PLOG reaction, which Cantera does not keep (813 lines); REV with A = 0, where Cantera has no
reverse reaction (412 lines in n-heptane, 658 in iso-octane); the lines taken out of the copies. A repaired line is compared as repaired. HIGH, Chebyshev, FORD and RORD occur in none of the files. Our reader keeps
LOW, TROE, SRI and PLOG as text, and the comparison itself turns that text into numbers. The code that uses these lines elsewhere is not tested by it.
The comparison can fail: six hand-made changes of a GRI-Mech 3.0 copy, one number or mark each, are each reported once and in the right field.
Still, agreement is a test and not a proof: ck2yaml may have the same blind spots as our reader. Cantera is outside every verdict.
`results/cantera_fields.json` has the counts per file and field, every difference with its line and both values, and what was not compared.

Four things were added to our reader for this survey, each with a test: the TRANSPORT section of a combined file; `HV` in an
equation as a photon (a rate form we do not test); element counts such as `1.`; and default temperatures between blanks. The
energy unit of the DLR file was tested against a hand calculation. The number of species and reactions read is that of
`data/mechanisms.toml` for all 13.

What the reader could not read is reported by line and not guessed. In JetSurF 2.0 the card of HCCOH is unreadable, so lines
763 and 838 are undecided. The LLNL files have cards with a digit out of its column; where we repaired one, the certificate
says so. Repeated thermo entries that differ occur in the ethanol, JetSurF, n-heptane, iso-octane and AramcoMech files: the first is used.
Eight findings on 500-2000 K have a rate that uses such a card. In JetSurF these are 2092r, 4507r and 4172r: C2H5-2-SAX1C6H10
has two cards with other coefficients, and the two of C6H10-12 have the same coefficients and another Tmid. In AramcoMech they are 3406r, 4974r and 6594r; 2277r in n-heptane and
2319r in iso-octane are one reaction, CH3+IC3H7(+M)=>IC4H10(+M), with the printed kinf. We repeated the runs of
JetSurF and AramcoMech with the last entry (`--duplicates last`, accepted by the checker as well). One verdict changes: 2092r is then VERIFIED at
F = 1. 4507r stays above 10, at 49.7 (floats). For n-heptane and iso-octane we have floats every 5 K only: the largest ratio is 2.85 with the first card and 5.14 with the last,
so both are above 2 and not above 10 either way.

## Correction, 29 December 2026: falloff lines

*What we claimed.* The certificates for a falloff line said "k for P -> infinity", and this note said that falloff reactions "are
tested only in the high-pressure limit, which no experiment may reach".

*Why that was not what was tested.* The checkers test the printed high-pressure rate constant kinf(T), the first three numbers of
the line, in reverse the printed REV rate if there is one, otherwise kinf/Kc. The rate formula goes to another value at infinite pressure, kinf Finf: Finf = 1 for LOW alone,
Fcent^(1/(1 + 1/0.14^2)) for TROE and d T^e for SRI, and the rate is 0 if all efficiencies are zero
([derivation](collision-limit.md#falloff-lines-what-is-tested)). So VERIFIED and REFUTED could both be false for the claim as we
worded it. A comparison with an independent implementation found this
([round 4](attack-moving-frame.md#the-fourth-attack-independent-implementations)).

*What we claim now.* The verdicts are about the printed constant, not about the rate that the mechanism uses at any pressure.
REFUTED: the printed constant is above F k_lim, and the mechanism need not reach that rate. VERIFIED: it is not above F k_lim, and
with Finf > 1 the formula can still exceed it at high pressure. The sums "with high-pressure limits" are sums of such constants, with
PLOG lines at their highest printed pressure.

*No verdict changes under the new claim,* because the number tested is the same. We compared the program before and after the change for
all 13 mechanisms and both temperature ranges: the directions, their classes, what is left out and why, and the sums are the same, and the
enclosures of ln(k/k_lim) at 41 temperatures are identical as printed. For 6 mechanisms (both hydrogen files, Galway NOx, San Diego, FFCM-1 and GRI-Mech 3.0)
we also made the certificates again, with the published numbers (`tools/recheck.py --quick`). The other 7 followed with the last wording, below. Certificates made before the change carry
the old claim, so the checkers now reject them, and they have to be made again.

*The words changed once more on the same day.* The claim said "in reverse kinf/Kc" without the exception for a printed REV rate, which the calculation and the
assumptions of every certificate had ([round 5](attack-moving-frame.md#the-fifth-attack-both-collision-checkers-against-an-independent-implementation)). The number tested is the same, and no
falloff line in the 13 files has a REV line (our count), so nothing in the tables depends on it. But the checkers compare the claim word for word: the certificates of the 6 mechanisms above are rejected too. With this wording the certificates of all 13 mechanisms were made and checked again (`tools/recheck.py --all`), with the published numbers.

*What Finf would change: a float estimate, not certified.* `experiments/survey1/finf.py` computes the largest k/k_lim with kinf and with
kinf Finf at every 1 K of both ranges, for 562 single directions and 519 sums. With kinf its counts above F = 1, 2, 10 and 100 are the
certified ones for every mechanism. With kinf Finf one verdict on a single direction would change, and the sum that contains it:

| Mechanism | T range (K) | F | lines | direction | largest k/k_lim, printed kinf | with kinf Finf | at T (K) |
|---|---|---|---|---|---|---|---|
| JetSurF 2.0 | 300-2500 | 1 | 4799 reverse | C2H5+CH3-2-C4H5-13(+M)=>CH3-3-TAXC6H10(+M) | 0.9968 | 1.0300 | 300 |
| JetSurF 2.0 | 300-2500 | 1 | 4784 reverse, 4799 reverse | sum of C2H5 + CH3-2-C4H5-13 | 0.9968 | 1.0300 | 300 |

Both are VERIFIED in our tables, and remain so for the printed constant. Over all 13 files Finf lies between 0.811 and 1.058, both in JetSurF.
It is above 1 at some temperature on 123 falloff lines of JetSurF, 3 of CRECK and 2 each of AramcoMech 3.0 and FFCM-1. The estimate has two gaps:

- DLR prints three zeros after the first TROE number on 8 of the tested lines. The first number is 0.5 on 433, 451, 574 and 728, 0.60 on 492, 0.36 on 570, 0.45 on
  586 and 0.35 on 686 ([correction](falloff-pressure.md#correction-30-december-2026-the-troe-numbers-of-eight-dlr-lines)). T*** and T* are 0, so Fcent is not
  defined as printed. Where Finf is not defined the estimate uses 1 and lists the line, so for these lines it says nothing about the formula.
- T** = 0 is read as "no third term", as Cantera does. Besides those 8 lines this concerns DLR 563, 579, 713 and 888.

No falloff line in the 13 files has all efficiencies zero. The numbers are in `results/finf.json`.

## Limits

- k_lim uses the sigma and epsilon of the mechanism's own file, also for polar molecules and excited species. A direction
  with a charged reactant, or with a reactant whose coefficient is not an integer, is not tested; the tables of reasons have no such case, so none is hidden there.
- For falloff reactions only the printed kinf(T) is tested: not the rate at a finite pressure, and not the value of the rate
  formula at infinite pressure ([correction](#correction-29-december-2026-falloff-lines)). That holds for all tables of this note. Lines
  that we found above k_lim at 1 or 100 atm of N2 are certified as well: [falloff-pressure.md](falloff-pressure.md#now-certified). A line that is not among them is
  undecided at that pressure, unless a bound for every pressure covers it.
- For PLOG, "every pressure" rests on the interpolation in ln P and on a constant rate beyond the printed pressures. A program with
  another rule can give other rates between them.
- The sums over a pair leave out A + B (+M) and A + B + M at finite pressure. In the tables of this note, pairs with such channels are tested only in the
  limit P -> 0 and, for A + B (+M), as a sum with the printed kinf(T), which is not the total rate at any pressure. For many pairs a bound of
  the total at every pressure is proved in [falloff-pressure.md](falloff-pressure.md#now-certified), not in the tables here.
- VERIFIED says nothing about the accuracy of a rate, only that it is not above the limit.
- A mechanism can be used for a narrower range than ours. We did not read the papers of the mechanisms for their ranges.
- We did not tell the authors. We looked at other versions of the files for four places only, and
  for the sources of four PLOG lines ([survey-sources.md](survey-sources.md)), not for the other lines named here.

## Three forms counted in the raw text

`experiments/survey1/raw_lines.py` looks for three forms in the text of the 13 mechanisms (reactions, thermo and transport file), without our reader, after
cutting off the comments. `tests/test_not_tested.py` pins the counts.

| Form | Lines |
| --- | --- |
| `(+HV)`, a photon written like the collider of a falloff line | 0 |
| `HV` as a word | 1: Galway hydrogen/syngas 2013, `h2_co_nuig_chem.inp:190`, `OH*<=>OH+HV` |
| `1` in column 80 right after a card that ends in `&` | 0 |

The last 0 says little: no line of these files ends in `&`, so the form with a continued element line does not occur at all. Of the first cards of thermo entries, with
`1` in column 80, there are thousands.

## Commands

    python3 -I tools/fetch.py                                          # the files, into cache/
    uv run --locked python experiments/survey1/survey.py search KEY    # certificates, into out/survey1/
    uv run --locked python experiments/survey1/survey.py check KEY     # the separate checkers; writes results/KEY.json
    uv run --locked python experiments/survey1/balance.py search KEY   # the same two steps for explicit reverse rates
    uv run --locked python experiments/survey1/balance.py check KEY
    uv run --locked python experiments/survey1/compare_cantera.py KEY
    uv run --locked python experiments/survey1/compare_fields.py KEY   # every number, field by field
    uv run --locked python experiments/survey1/compare_cantera_totals.py KEY     # sums with PLOG; needs the certificates
    uv run --locked python experiments/priorart2/their_method.py KEY   # the published method; KEY is aramco or ffcm1
    uv run --locked python experiments/priorart2/their_list.py KEY FILE    # their printed list; FILE is theirs, not in the repository
    uv run --locked python experiments/priorart2/their_method.py --table1        # Table 1; needs the certificates of aramco
    uv run --locked python experiments/survey1/table.py --write        # the tables of this note, and the CSV files
    uv run --locked python experiments/survey1/author_table.py --write        # notes/author-table.md and its data files
    uv run --locked python experiments/survey1/compare_recompute.py --rerun      # its rows against the recomputation by another model
    uv run --locked python experiments/survey1/compare_grid.py         # two plain grids in floats, about 3 minutes; results/compare_grid.json
    uv run --locked python experiments/survey1/compare_grid.py --write # its tables in this note
    uv run --locked python experiments/survey1/not_tested.py --write   # directions and lines not compared, by reason; results/not_tested.json
    uv run --locked python experiments/survey1/raw_lines.py --write    # HV and column 80 in the raw text; results/raw_lines.json
    uv run --locked python experiments/survey1/lookup.py KEY 10        # the largest ratios with their lines in the file
    uv run --locked python experiments/survey1/lookup.py KEY 10 300-2500 PLOG    # the same for PLOG lines, by pressure
    uv run --locked python experiments/survey1/finf.py                 # float estimate: what kinf Finf would change; results/finf.json
    uv run --locked python experiments/survey1/falloff.py              # float estimate: k(T, P) of falloff lines; results/falloff.json
    uv run --locked python experiments/survey1/compare_cantera_falloff.py        # its formulas against Cantera
    uv run --locked python experiments/survey1/compare_falloff.py      # the certified claims at a pressure against these floats
    uv run --locked python experiments/survey1/compare_results.py 62f465d        # verdicts now against those of a commit

KEY is one of the names in `experiments/survey1/mechanisms.py`. `results/survey.csv` has the verdict counts and
`results/unbalanced.csv` every reaction that does not balance exactly or is undecided. The mechanism files and the
certificates are not in the repository: no licence clearly allows us to pass the files on.

`62f465d` is the last commit before PLOG was added to the sums, `c3d7c46` the last before any PLOG test. Against both, for all
13 mechanisms and both ranges, every verdict on a single direction that existed then is the same now, and so is every sum over
a pair without a PLOG channel. The sums that changed all have one.

On our machine `survey.py search`, with single directions and sums on both ranges, takes 83 s for AramcoMech and 126 s for
CRECK.
