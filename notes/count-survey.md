# How many entries have kf/kr off by more than a factor 2 at 1000 K: at least 196 and 255 in two related LLNL files, 14 in CRECK, 2 in DLR, 0 in LLNL hydrogen

2026-12-30. The rules and what we expected were committed before each count:
[experiments/count_all/README.md](../experiments/count_all/README.md).

**What we count.** Take some thermo data. They give an equilibrium constant for every reaction. We call an entry *off* if its kf/kr
differs from that constant by more than a factor F. This may be deliberate: some authors choose measured rates for both directions. It
also does not say which of the two rates is at fault. N(T, F) is the smallest number of tested entries that are off at temperature T,
over all possible thermo data. In other words, it is the smallest number to leave out so that some thermo data bring all others within F.

**Result.** At 1000 K, whatever thermo data one takes, at least 196 of the 2014 tested entries of LLNL n-heptane are off by more than a
factor 2, also if the printed digits may vary (counted [before](detailed-balance.md#how-many-entries-are-off)). In LLNL iso-octane it is
at least 255 of 3063 (252 within the digits), in CRECK 14 of 528, in DLR 2 of 25 and in LLNL hydrogen 0 of 17.

The two large counts come from two related files. Of the tested entries of iso-octane, 1270 have the same equation as one of n-heptane,
and 1183 of these also the same printed parameters. So we also counted on the 1793 entries of iso-octane whose equation is not
tested in n-heptane. There N is 108 to 140 at F = 2 (104 to 138 within the digits) and 48 to 64 at F = 10 (48 to 63). So at F = 2 and 10 iso-octane is not only n-heptane again. At F = 1000 it mostly is: N of the 1793 is 1, against 12 or 13 for
the whole file ([below](#iso-octane-without-what-it-shares-with-n-heptane)).

We cannot say how common large counts are. In DLR and CRECK more than 90 % of the lines (455 of 505 and 13397 of 14462) have no
reverse rate that we can test, so their numbers say little about those files as a whole.

Certified bounds [lower, upper] on N at 1000 K, as printed:

<!-- table result -->
| Mechanism | tested entries | lines not tested | F = 2 | F = 10 | F = 1000 | N / tested, F = 2 |
| --- | --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (earlier note) | 17 | 2 | [0, 0] | [0, 0] | [0, 0] | 0.0 % of 17 |
| DLR C1-C4 | 25 | 455 | [2, 2] | [2, 2] | [0, 0] | 8.0 % of 25 |
| CRECK C1-C16 | 528 | 13397 | [14, 14] | [0, 0] | [0, 0] | 2.7 % of 528 |
| LLNL n-heptane 3.1 (earlier note) | 2014 | 808 | [196, 227] | [80, 80] | [11, 11] | 9.7 to 11.3 % of 2014 |
| LLNL iso-octane 3 | 3063 (1183 of them also in n-heptane) | 728 | [255, 336] | [99, 156] | [12, 13] | 8.3 to 11.0 % of 3063 |
<!-- end -->

The two rows marked "earlier note" are copied from [detailed-balance.md](detailed-balance.md#how-many-entries-are-off); the
others were counted for this note. We draw no line for what is a "large" N.

## All temperatures and factors

<!-- table all -->
| Mechanism | T/K | as printed, F = 2 | as printed, F = 10 | as printed, F = 1000 | within digits, F = 2 | within digits, F = 10 | within digits, F = 1000 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| LLNL hydrogen (earlier note) | 500 | [0, 0] | [0, 0] | [0, 0] | [0, 0] | [0, 0] | [0, 0] |
| LLNL hydrogen (earlier note) | 1000 | [0, 0] | [0, 0] | [0, 0] | [0, 0] | [0, 0] | [0, 0] |
| LLNL hydrogen (earlier note) | 1500 | [0, 0] | [0, 0] | [0, 0] | [0, 0] | [0, 0] | [0, 0] |
| LLNL hydrogen (earlier note) | 2000 | [0, 0] | [0, 0] | [0, 0] | [0, 0] | [0, 0] | [0, 0] |
| DLR C1-C4 | 500 | [4, 4] | [2, 2] | [2, 2] | [4, 4] | [2, 2] | [2, 2] |
| DLR C1-C4 | 1000 | [2, 2] | [2, 2] | [0, 0] | [2, 2] | [2, 2] | [0, 0] |
| DLR C1-C4 | 1500 | [2, 2] | [2, 2] | [0, 0] | [2, 2] | [2, 2] | [0, 0] |
| DLR C1-C4 | 2000 | [2, 2] | [2, 2] | [0, 0] | [2, 2] | [2, 2] | [0, 0] |
| CRECK C1-C16 | 500 | [62, 71] | [2, 3] | [0, 0] | [61, 72] | [2, 2] | [0, 0] |
| CRECK C1-C16 | 1000 | [14, 14] | [0, 0] | [0, 0] | [12, 13] | [0, 0] | [0, 0] |
| CRECK C1-C16 | 1500 | [6, 7] | [0, 0] | [0, 0] | [5, 6] | [0, 0] | [0, 0] |
| CRECK C1-C16 | 2000 | [5, 5] | [0, 0] | [0, 0] | [5, 5] | [0, 0] | [0, 0] |
| LLNL n-heptane 3.1 (earlier note) | 500 | [217, 319] | [131, 142] | [28, 28] | [212, 309] | [131, 138] | [28, 28] |
| LLNL n-heptane 3.1 (earlier note) | 1000 | [196, 227] | [80, 80] | [11, 11] | [196, 222] | [79, 79] | [11, 11] |
| LLNL n-heptane 3.1 (earlier note) | 1500 | [154, 194] | [46, 46] | [8, 8] | [147, 194] | [45, 45] | [8, 8] |
| LLNL n-heptane 3.1 (earlier note) | 2000 | [138, 185] | [38, 38] | [7, 7] | [134, 175] | [37, 37] | [7, 7] |
| LLNL iso-octane 3 | 500 | [299, 451] | [165, 211] | [26, 31] | [298, 451] | [162, 209] | [27, 31] |
| LLNL iso-octane 3 | 1000 | [255, 336] | [99, 156] | [12, 13] | [252, 335] | [98, 153] | [12, 13] |
| LLNL iso-octane 3 | 1500 | [229, 300] | [52, 83] | [8, 8] | [224, 297] | [50, 72] | [7, 8] |
| LLNL iso-octane 3 | 2000 | [202, 262] | [38, 63] | [5, 7] | [201, 258] | [36, 58] | [5, 7] |
<!-- end -->

Each cell is the output of a separate search. N within the digits is never more than N as printed, so a smaller upper bound as
printed also holds within the digits, and a larger lower bound within the digits also holds as printed. The table shows the
bounds as they were found.

Each count belongs to one temperature. Counts at different temperatures must not be added.

## What was not tested

JetSurF 2.0 has one pair of one-way lines and was left out, as in [survey.md](survey.md).

<!-- table not tested -->
| Mechanism | lines | lines tested | as entries | not tested, and why |
| --- | --- | --- | --- | --- |
| LLNL hydrogen (earlier note) | 21 | 19 | 17 | 2 pressure-dependent rate (falloff, PLOG, Chebyshev) |
| DLR C1-C4 | 505 | 50 | 25 | 429 reversible without REV; 15 pressure-dependent rate (falloff, PLOG, Chebyshev); 11 one direction only: no reverse rate in the file |
| CRECK C1-C16 | 14462 | 1065 | 528 | 11791 one direction only: no reverse rate in the file; 1135 reversible without REV; 357 pressure-dependent rate (falloff, PLOG, Chebyshev); 113 elements or charge do not balance exactly; 1 same rate law as a line whose reverse rate comes from the thermo data |
| LLNL n-heptane 3.1 (earlier note) | 2827 | 2019 | 2014 | 35 pressure-dependent rate (falloff, PLOG, Chebyshev); 412 one direction only: REV with A = 0; 185 reversible without REV; 176 one direction only: no reverse rate in the file |
| LLNL iso-octane 3 | 3796 | 3068 | 3063 | 658 one direction only: REV with A = 0; 38 reversible without REV; 32 pressure-dependent rate (falloff, PLOG, Chebyshev) |
<!-- end -->

An entry is one line, or a sum of lines with the same rate law. In the LLNL files the reverse rates are on REV lines. In DLR and
CRECK every tested entry is made of separate one-way lines, at least one for each direction.

## iso-octane without what it shares with n-heptane

Leaving out every tested entry of iso-octane whose equation is tested in n-heptane leaves 1793 of its 3063 entries. This count was
added after the others; its rule and our expectation were committed before it ran. At 1000 K:

<!-- table rest -->
| F | mode | the 1793 entries | n-heptane, 2014 entries | at least, both together | all 3063 entries of iso-octane |
| --- | --- | --- | --- | --- | --- |
| 2 | as printed | [108, 140] | [196, 227] | 304 | [255, 336] |
| 2 | within digits | [104, 138] | [196, 222] | 300 | [252, 335] |
| 10 | as printed | [48, 64] | [80, 80] | 128 | [99, 156] |
| 10 | within digits | [48, 63] | [79, 79] | 127 | [98, 153] |
| 1000 | as printed | [1, 1] | [11, 11] | 12 | [12, 13] |
| 1000 | within digits | [1, 1] | [11, 11] | 12 | [12, 13] |
<!-- end -->

**The sum.** The entries tested in n-heptane and these 1793 have no reaction in common, so no entry is counted twice, and each lower bound
holds for any thermo data. Hence, for the same T and F, at least the sum of the two lower bounds are off over both sets together, even if
each file has its own thermo data: at F = 2 at least 304 of 2014 + 1793 = 3807 entries, 300 within the digits.

The upper bounds do not add up to one for the full iso-octane file. That file has its own 1270 entries in place of those of n-heptane, 87 of
them with other printed parameters, and a cycle can use entries of both parts. What holds is that N of the 1793 is at most N of the full file.

The lower bounds rest on different checkers: those of the 1793 on the merged one, those of n-heptane at F = 2 and 10 on the prototype with a
tree ([Method](#method)).

As a share at F = 2, as printed, N is 6.0 to 7.8 % of the 1793 entries and 9.7 to 11.3 % of the 2014 of n-heptane. We had expected about the
same share in both, measured against the number of entries minus the rank of their stoichiometry. At F = 2 it is 9 to 12 % of that number
(1164) here, against 13 to 15 % of 1540 in n-heptane.

## n-heptane without 25 suspect lines

Nineteen lines of n-heptane have a direction that looks switched off, and 8 are found by a fixed rule for placeholders. Two are in
both lists, so there are 25 lines, and each is an entry of its own. Leaving out 25 entries lowers N by at most 25. As N is
at least 196, at least 171 of the other 1989 entries are off by more than a factor 2, in both modes. This was added later: with
the bound known before the run the subtraction gave 151, and the direct search gave 168. So these lines are not what makes the count at F = 2 high. At F = 1000 they matter more: N is 6 without
them and 11 with them.

At 1000 K:

<!-- table without -->
| F | mode | direct bounds | lower bound by subtraction |
| --- | --- | --- | --- |
| 2 | as printed | [168, 211] | 171 |
| 2 | within digits | [168, 207] | 171 |
| 10 | as printed | [62, 78] | 55 |
| 10 | within digits | [59, 80] | 54 |
| 1000 | as printed | [6, 6] | 0 |
| 1000 | within digits | [6, 6] | 0 |
<!-- end -->

Both lower bounds hold, so the larger one counts. The 19 lines were picked by looking at the rates, not by a rule.

## Method

The programs are those of the earlier note, unchanged, and the proof is there under
["Why the bounds hold"](detailed-balance.md#how-many-entries-are-off). One exception: the improved n-heptane bounds, among them the
exact values at F = 10 and the 196 at 1000 K, were found later and rest on
[a prototype checker with a tree](detailed-balance.md#how-many-entries-are-off). In short: around a cycle of reactions the equilibrium
constants cancel for any thermo data. If the rates around a cycle do not cancel within F, at least one of its entries is off by more than F. Cycles with
weights that add up to at most 1 on every entry give the lower bound. The upper bound is a list of entries to leave out,
with free energies that bring all others within F. The search is not trusted. A separate checker tests closure and
weights exactly and the inequalities in ball arithmetic, and only what it accepts is in the tables.

The iso-octane overlap compares equations, and the printed values and last digits of A, n and E in both directions. With the same
equation and any parameters it is 1270 entries.

## Limits

- N counts ratios. It does not say which reactions are off, or which of kf and kr is at fault. Other sets of the same size may do as well.
- The upper bound is for the tested entries. The lower bound extends to the untested lines only if they are added as entries that
  each count as one when left out, and change no tested entry.
- F = 2 is a choice, not a measured uncertainty.
- Five mechanisms, three of them from one group, are not a sample from which one can say how common this is. Large counts appear in two
  of them, and these two are related.
- DLR has only 25 tested entries.
- The gaps are wide where N is large. For iso-octane at 1000 K and F = 10 the upper bound is 1.6 times the lower one.

## What we expected, and what was wrong

At 1000 K, as printed, if nothing else is said:

| Expected before the counts | Found | |
|---|---|---|
| DLR: 3 to 8 at F = 2; 1 to 4 at F = 10; 0 or 1 at F = 1000 | 2; 2; 0 | first wrong |
| CRECK: [20, 40]; [0, 5]; 0 | 14; 0; 0 | first wrong |
| iso-octane: [240, 330]; [90, 120]; [12, 18] | [255, 336]; [99, 156]; [12, 13] | first two upper bounds higher than expected |
| N / tested at F = 2: highest in DLR (12 to 32 %), 8 to 11 % in iso-octane, 4 to 8 % in CRECK | 8.0 % of 25; 8.3 to 11.0 % of 3063; 2.7 % of 528; n-heptane has at least 9.7 % of 2014 | wrong for DLR and CRECK |
| N falls as T rises in most rows | the bounds never rise with T and mostly fall, but neighbouring intervals often overlap | agrees, not proved for every step |
| N within the digits at most 5 % below N as printed | CRECK at 1000 K and F = 2: 12 or 13 against 14, so 7 to 14 % | wrong there; open where the intervals are wide |
| Overlap of iso-octane with n-heptane: 1500 entries | 1183 | wrong |
| n-heptane without the 25 lines: lower bound 160 to 172; at least 50; 2 to 6 | 168; 62; 6 | right |
| Added later, the 1793 entries of iso-octane: [130, 180]; [45, 75]; [2, 6] | [108, 140]; [48, 64]; [1, 1] | F = 2 too high, F = 10 right, F = 1000 too high |
| the same within the digits: equal or lower by at most 3 | lower by 4 and 2; 0 and 1; 0 and 0 | the lower bound at F = 2 fell by 4; N itself is not known there |
| so, with n-heptane, at least 326; 125; 13 | 304; 128; 12 | first and last too high |
| time for these: 5 to 10 minutes | 5.5 minutes | right |
| iso-octane: 45 minutes per pair of temperatures; the others less than 5 | 24 and 26 minutes; at most 4.2 | first wrong |

## Prior art

Counting the fewest constraints to delete is a known problem, *minimum IIS cover*, and the covering form, cycles made when needed
and the bound from a linear program were all there before us. What we add in method is small: certificates that a separate program
checks, with room for the printed digits. Our searches found no such count for detailed balance.
[What we read, and what we did not](prior-art.md#the-fewest-entries-to-leave-out).

## Commands and cost

```sh
python3 -I tools/fetch.py                                    # the mechanism files, which are not in this repository
uv run python experiments/count_all/run.py                   # all searches, one after the other
uv run python experiments/count_all/rest.py                  # iso-octane without what it shares with n-heptane
uv run python experiments/count_all/collect.py               # checks every certificate and writes results.json
python3 experiments/count_all/table.py --write               # the tables of this note
```

One process at a time, on a shared machine with a load of about 14. The limit was 2 hours per mechanism. The run
`isooctane-rest-1000` was added later, with a limit of 25 minutes and a load of about 17.

<!-- table cost -->
| run | end | wall/s | CPU/s | memory/MB | check/s | certificates/MB |
| --- | --- | --- | --- | --- | --- | --- |
| dlr-1000-1500 | ended | 6 | 4 | 96 | 0 | 0.02 |
| creck-1000-1500 | ended | 55 | 31 | 190 | 14 | 0.07 |
| isooctane-1000-1500 | ended | 1417 | 784 | 1351 | 11 | 1.01 |
| heptane-without-1000 | ended | 250 | 158 | 691 | 4 | 0.38 |
| dlr-500-2000 | ended | 5 | 3 | 92 | 1 | 0.03 |
| creck-500-2000 | ended | 74 | 32 | 192 | 13 | 0.11 |
| isooctane-500-2000 | ended | 1577 | 842 | 1351 | 7 | 1.17 |
| isooctane-rest-1000 | ended | 331 | 144 | 568 | 9 | 0.34 |
<!-- end -->

The certificates are not in the repository. The sources of the mechanism files are in `data/mechanisms.toml`.
