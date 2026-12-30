# How many entries are off, for every mechanism with explicit reverse rates

Rules, written on 2026-12-30 and committed before any count of this experiment was run. What N(T, F) is and why the bounds hold:
[detailed-balance.md](../../notes/detailed-balance.md). The result goes to `notes/count-survey.md`.

## What is run

- **Mechanisms:** dlr, isooctane, creck, by their keys in `experiments/survey1/mechanisms.py`. llnl-h2 and heptane were counted before.
  Their values are copied from `detailed-balance.md` and labelled so. JetSurF 2.0 has one pair of `=>` lines and stays out, as in the
  survey.
- **T** = 500, 1000, 1500 and 2000 K. **F** = 2, 10 and 1000. As printed, and within the printed digits.
- **Program:** `chemcert.balance_count` with its defaults (`--rounds 4`), used as it is. The reading options are those of `mechanisms.py`.
- **Order:** T = 1000 and 1500 K first for each mechanism, smallest file first (dlr, creck, isooctane), then n-heptane without the suspect
  lines, then 500 and 2000 K. One process at a time, one certificate file per mechanism and pair of temperatures.
- **Time limit:** 2 hours of wall time per mechanism, both pairs together. A pair that is stopped by it leaves no certificate.
- **n-heptane without suspect lines:** the 19 lines with a switched-off direction (picked by looking at the rates) and the 8 of the fixed
  rule `--leave-out-placeholders`, at 1000 K, with the three F. This has its own limit of 2 hours.

No other choice will be made later, unless it is labelled as added later.

## What is reported

- Every row, also a 0, a wide gap, and a run that did not end.
- N always with the number of tested entries, and with the number of lines not tested and why.
- Only what `chemcert.balance_count_check` accepts is called certified. `results.json` is made from checked certificates only.
- Certificates stay in `out/`, which is not in the repository. Their size is reported.
- **Overlap of iso-octane with n-heptane.** The two files share their C0-C7 chemistry, so iso-octane is not an independent case. Beside its
  row stands how many of its tested entries are also tested in n-heptane with the same equation and the same printed forward and reverse
  parameters. Same equation: the same species names with the same coefficients on the same side, and M if there is one; the order within a
  side does not count. Same parameters: the same value and the same last printed digit for each of A, n and E, both directions.
  Third-body efficiencies are not compared, because M cancels in kf/kr. We also give the number with the same equation, whatever the
  parameters.

## How we will read it

If N is large only in the LLNL files, that is the result, and the title and first paragraph of the note say so. We draw no line for "large"
afterwards: we print N and N / tested.

## What we expect

Known before the counts, from `experiments/survey1/results/balance.json`, for 500 to 2000 K:

| | smallest size(T) as printed | largest | within the digits | so |
|---|---|---|---|---|
| dlr | 2.867 | 11.186 | 2.858 to 11.179 | N >= 1 at every T for F = 2 and 10 (ln 10 = 2.303), and at one T or more for F = 1000 (6.908) |
| isooctane | 23.478 | 30.021 | 23.468 to 30.008 | N >= 1 at every T for all three F |
| creck | 1.148 | 2.849 | 1.140 to 2.843 | N >= 1 at every T for F = 2 (0.693), at one T or more for F = 10, and N = 0 at every T for F = 1000 |

"At one T or more" is about the whole range, not about our four T. Also N is at most (tested entries) - (rank of their stoichiometry),
because free energies can fit any independent set of entries exactly. We computed these ranks before writing this: dlr 25 - 13 = 12,
creck 528 - 87 = 441, isooctane 3063 - 803 = 2260, and for comparison n-heptane 2014 - 474 = 1540.

The rest is a guess. Bounds [lower, upper] as printed, at 1000 K:

| | F = 2 | F = 10 | F = 1000 | reason |
|---|---|---|---|---|
| dlr | 3 to 8, both ends equal | 1 to 4 | 0 or 1 | at most 12 can be needed, and the size is large |
| creck | [20, 40] | [0, 5] | [0, 0] | the size is small; it is just above ln 10 at its largest |
| isooctane | [240, 330] | [90, 120] | [12, 18] | n-heptane has 9 to 11 % at F = 2, and we expect about the same share in a larger file of the same family |

- N / tested at 1000 K and F = 2: highest in dlr (12 to 32 %), about 8 to 11 % in isooctane, 4 to 8 % in creck.
- N falls as T rises in most rows, as in n-heptane.
- N within the digits is at most 5 % below N as printed.
- Overlap: about half of the 3063 entries of isooctane, 1500.
- n-heptane without the 25 lines, F = 2: a direct lower bound between 160 and 172, so better than 151, because some of the 25 need not be
  left out at all. F = 10: at least 50. F = 1000: 2 to 6.
- isooctane needs about 45 minutes per pair of temperatures; the others less than 5.

## The subtraction for n-heptane

Let D be a set of d entries, and N' the count without them. If S is enough for the rest, S and D together are enough for all entries, so
N <= N' + d and N' >= N - d. This needs the 25 lines to be at most 25 entries, and that leaving out a line leaves the other entries as they
are. Both hold: 19 + 8 lines with 1229 and 1339 in both lists are 25 lines, and each is a tested entry of its own, not a part of a sum of
duplicates (we looked at the entry names; `overlap.py` counts it again). So N >= 176 (174 within the digits) gives N' >= 151 (149). The
search is heuristic, so its direct bound may be lower or higher, and the better of the two holds.

*Added later, 2026-12-30.* The numbers 176, 174, 151 and 149 above are those known before the run. N >= 196 has been shown since, as
printed and within the digits ([detailed-balance.md](../../notes/detailed-balance.md#how-many-entries-are-off)), so the subtraction now
gives N' >= 171 in both. That is more than the 168 of the direct search. The share "9 to 11 %" of n-heptane in the table of guesses is
also from before; it is now 196 to 227 of 2014.

## Added later: iso-octane without what it shares with n-heptane

Written on 2026-12-30, after the counts above were known and before this one was run.

**What is run.** The tested entries of iso-octane whose equation is not that of a tested entry of n-heptane, by the comparison "same
equation" above, whatever the parameters. `overlap.py` finds 1270 of the 3063 entries with the same equation; 1793 are left. T = 1000 K,
F = 2, 10 and 1000, as printed and within the digits, with the program, defaults and reading options of the iso-octane runs above. The
shared entries are left out by `--leave-out`, which drops whole entries and changes no other; a test compares the result with the full
file. One process, at most 25 minutes. Every row is reported, whatever comes out.

**How we will read it.** No equation of the 1793 is tested in n-heptane, also not reversed or with other multiples (we compared them),
so the entries tested in n-heptane and these 1793 have no reaction in common. For any thermo data for the first file and any for the
second, the same or not, at least N(n-heptane) entries of the first set and at least N(rest) of the second are off, so together at least
the sum of the two lower bounds, for the same T and F.

Upper bounds do not add up to an upper bound for the full iso-octane file. That file has its own 1270 entries in place of those of
n-heptane, some with other parameters; and cycles that use entries of both parts are in neither count, so one set of thermo data
need not serve both parts. What does hold is N(rest) <= N(full iso-octane), because leaving out entries only removes cycles.

If N of the rest is small, the note will say plainly that iso-octane is mostly n-heptane again. We draw no line for "small".

**What we expect.** Computed before writing this: the stoichiometry of the 1793 entries has rank 629, so N <= 1793 - 629 = 1164. For
n-heptane the same difference is 1540 and for the full iso-octane file 2260. Known: N(rest) is at most 336, 156 and 13 as printed.

The guess: N is about the same share of that difference as in n-heptane, where it is 13 to 15 % at F = 2 and 5 % at F = 10. That gives 148
to 172 and about 60. At F = 1000 it would give 8, but then the shared entries should have about as many, and the full file has at most 13;
so we expect less. Within the digits: the same, or lower by at most 3.

| 1000 K, as printed | F = 2 | F = 10 | F = 1000 |
|---|---|---|---|
| bounds we expect [lower, upper] | [130, 180] | [45, 75] | [2, 6] |
| so, with n-heptane, at least | 196 + 130 = 326 | 80 + 45 = 125 | 11 + 2 = 13 |

In words: iso-octane is not only n-heptane again. Time: 5 to 10 minutes.

## Commands

```sh
python3 -I tools/fetch.py
uv run python experiments/count_all/run.py       # all searches, one after the other; continues after a stop
uv run python experiments/count_all/overlap.py   # iso-octane against n-heptane, and the 25 lines
uv run python experiments/count_all/rest.py      # added later: iso-octane without what it shares with n-heptane
uv run python experiments/count_all/collect.py   # checks every certificate, writes results.json
python3 experiments/count_all/table.py --write   # fills the tables of notes/count-survey.md
```
