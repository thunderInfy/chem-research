Programs that use floats and prove nothing have no block: `chemcert.balance_residuals`, the tables and comparisons in `experiments/survey1`, and the scoping, estimate and simulation programs (`rhflih`, `rhfnonlocal`, `rhfscreen`, `rhfstrip`, `ignition1`, `jsr1`, `meas1`, `priorart2`, and every `estimate.py`, `compare.py`, `twoel/he.py`, `h2.py`, `h2plus.py`, `h2_integral.py`, `h2_singles.py`, `h2_vectors.py`). `twoel/h2_neumann.py` encloses integrals for H2 in ball arithmetic, but it is not a checker and gives no bound for H2 ([h2-integrals.md](h2-integrals.md)). `chemcert.twoel.h2_check` gives one and does not use it. `experiments/survey1/author_table.py` copies bounds that `chemcert.collision_check` accepted; only its bounds and answers at 1000 K are its own, in ball arithmetic with the functions of that checker. For the 55 directions of the base set above 10 k_lim, and for the one more whose transport entries differ (56 together), a second program, in floating point, gives the same values at 1000 K within its rounding, which is a comparison and not a certificate; for the others, above 1 k_lim and not shown above 10 (120 in the base set, 126 with the entries that differ), no second program computed the values at 1000 K ([author-table.md](author-table.md#recomputed-by-a-second-program)).

## Repaired: the collision checkers could accept false certificates (30 December 2026)

Until the repairs of 30 December 2026, `chemcert.collision_check` and `chemcert.collision_total_check` could accept a certificate whose verdict or stated scope is false. The normal search could produce some of these certificates too. This concerns the four collision claims below. If you used an earlier version, run the current checker on your certificates; it needs new ones where the printed claim or assumptions changed.

These are all the faults we know of, in the order in which they were found. The first repair closed these:

- A range that starts exactly at the Tmid of a species. The data that count at that one temperature were not tested, so the answer could be VERIFIED with a rate above the limit there.
- A species with the coefficient 0, as in `H+H=>H+H+0H2`. A line that changes nothing counted in the sum over A + B, which could make the sum falsely VERIFIED or REFUTED.
- A REFUTED sum was said to extend to the total although a left-out rate is not defined on the whole range, or could be negative. Only the signs of the printed numbers were tested.
- A line with rate 0 and no LOW, or with kinf = 0, vanished from the reasons.
- The temperature of a witness was printed rounded.
- Text in a certificate could print a line that looks like a verdict.
- A certificate with repeated keys was accepted, and a temperature of 1e309 ended in a crash.

After it, the repaired checkers still did the following. All of it is repaired now:

- They called the total of A + B VERIFIED or complete although a reverse rate with A = 0 had no equilibrium constant, for example for want of thermo data. The total was then not defined.
- They said that a REFUTED sum extends to the total (`refuted_extends`) over a left-out reverse rate for which our formula does not hold: a species that is not a gas, a line that does not balance, or orders printed with FORD or RORD.
- They accepted a lower bound at a printed PLOG pressure where the rates of one PLOG line do not have a positive sum, so that ln k has no value.
- "REFUTED within digits" takes a zero printed with an exponent (`0e1`) as exact. The printed assumptions did not say so. They do now; the rule is the same. The summary could also count such an item when its verdict was UNKNOWN.
- Two different gas names could look the same in the report of a falloff rate at one pressure.
- A rate without thermo data was said to vanish for P -> 0.
- A valid certificate with a very long node was rejected, a huge coefficient could exhaust the memory, and NaN was accepted in unused fields.

A third reading found the following, repaired since:

- If no transport entry has the exact name of a species, and several names fit it when case is ignored, the checkers used one of them. A within-digits REFUTED could then be false for another of these entries. Now such a species has no transport data.
- If a species has several entries with equal values but different digits (`5.68` and `5.680`), the first one in the file decided what "within digits" means. Now the widest digits count.
- A sum without falloff lines was said to be the total "for [M] -> 0". That is right only for P -> 0 at fixed T and composition. The effective [M] of a line can also vanish at a higher pressure, if the colliders have efficiency 0, and there a PLOG rate has another value.
- A species card with a negative number of atoms could give a negative mass, and still a collision limit.
- The claim about a falloff rate at one pressure was printed as its opposite, `k > F k_lim`, next to the word REFUTED. For a line with (+X) the report named the chosen bath gas and not X.
- An item that gives no bound and says only UNKNOWN was rejected, against the printed assumptions, unless a PLOG line was in it.

Found after that, and repaired since:

- If a species had a transport line that can be read and another of the same name that cannot, the checkers used the first, and could say VERIFIED or REFUTED. Now such a species has no transport data, whatever the case of the name: the other line could be one more entry with other values. A note in the file whose first word is the name of a species has the same effect, so a direction can be left out without need. In the 13 surveyed mechanisms no verdict changed ([ledger.md](ledger.md), K2.43).

**Our published results.** We know of no wrong published verdict. With the repaired checkers we reran, on 30 December 2026, the collision runs of all 13 surveyed mechanisms in both temperature ranges, and the comparisons with other definitions of the limit and with the last printed digit. No verdict and no class changed.

One published statement did change, with the first repair. Our notes said that every REFUTED sum in these runs holds for the total of A + B too. The certificates said so (`refuted_extends`), but the checker had tested only the signs of the printed numbers. After the repair it asked for a proof that every left-out rate is defined and not negative on the whole range. For five REFUTED sums on 300-2500 K there is no such proof, because a left-out reverse rate needs thermo data that end at 2000 K: C4H71-3+HO2, C4H7O2-1+OH, C4H5-N+OH and C4H5-I+HO2 in AramcoMech 3.0, and C5H5+OH in JetSurF 2.0. So, as statements about the total, these five had been published without a certificate; they were not shown to be false. For a short time our notes gave the step to the total as an argument of ours: all five are REFUTED at 300 K, where these data are defined and the left-out rates are positive.

This step is now part of the certificates. A REFUTED sum is about one temperature, so the checker now asks for the proof at that temperature only. It gives it for all five, at 300 K: there the total of A + B exceeds the limit. The certificates say nothing about these totals at other temperatures. Whether a sum is complete, and every VERIFIED, are still decided on the whole range. We compared the certificates of every sum over A + B in all 13 mechanisms and both ranges before and after this change. `refuted_extends` changed from false to true for these five and for 11 sums that are not REFUTED, where it has no meaning. Apart from the texts that explain it, nothing else changed ([survey.md](survey.md), [collision-limit.md](collision-limit.md)).

The repairs after the first changed no value. We compared every sum over A + B before and after them: its class, its lines, what is left out and why, and `refuted_extends`. The surveyed files have no coefficient 0 in an equation. One Tmid lies at the start of a surveyed range: CH2OCH in JetSurF 2.0, at 500 K. The largest of the four reverse rates concerned and their sums is 2.9e-6 of the limit there.

The repairs after the third reading changed one published number. We made the certificates of 9 of the 13 mechanisms with the code before and after them, in both ranges, and compared every value: LLNL and Galway hydrogen, Galway NOx, San Diego, FFCM-1, ethanol, DLR, JetSurF 2.0 and CRECK. No verdict and no bound as printed changed. In CRECK, C7H7 has two entries with different digits. For 2 C7H7 => C6H5C2H4C6H5 at 300 K the lower bound within the digits goes from 4.766 to 4.758 times the limit; it stays REFUTED at F = 1 and 2. The rerun of all 13 mechanisms on commit `6935c3f` ([survey.md](survey.md)) wrote the new number into the result file; it is the only bound that changed there.

**Who has read the checkers.** No person outside the team. A language model (gpt-6.3-astra, high effort) read them three times, on 30 December 2026, each time in a clean room: a session that sees only the files we give it. The first reading led to the first repair. The second had the repaired checkers, the report of the first reading and the changes made after it, and found the faults of the second list. The third could also run the checkers. It found the faults of the third list, and no false verdict for a species with one transport entry and a positive mass. The repairs after it were reviewed only by us.

## Repaired: the thermo and detailed-balance checkers (30 December 2026)

Until the repairs of 30 December 2026, `chemcert.check`, `chemcert.balance_check` and `chemcert.balance_count_check` could print something false for a certificate or an
input made for that purpose, and in some cases for a file that the normal search had handled. If you used an earlier version, run the search and the
checker again: the text of the assumptions changed, so the current checkers refuse old certificates. Each fault below was first reproduced with a test.

Thermo:

- The count of jumps above the limit could come from entries of the certificate that nobody had verified.
- A reaction with a photon (`HV`) took the thermo data of any record named HV, which gave a false jump of ln Kc.
- A jump of ln Kc was VERIFIED where another species of the reaction has no thermo data, or is not a gas.
- In a YAML file, `species: all` was read as the names `a` and `l`. The species then did not count as gases, and the claims about 5/2 were missing without a word.
- Certificates with different limits or rounding rules got one common summary. UNKNOWN jumps were missing from the count without a word.
- Some certificates of a wrong form were accepted (`"00"` as the two ends of an interval, `3.0000000000000001` as a line number).

Detailed balance:

- A duplicate line with A printed as `0.` was dropped, also from the claims within the printed digits, where such a zero stands for an interval. This gave false
  REFUTED answers and counts that were too high.
- Certificates with different F or ranges were all printed with the F and the range of the last one.
- A bare number as `reference-pressure` in a YAML file was taken as Pa, whatever the `units` of the file.
- The count checker printed texts of the certificate as they were, so that a certificate could add lines to the output.
- A species that is not a gas and stands on both sides was not noticed, and a third-body line without any collider was tested.

**Our published results.** No published verdict, interval or count was wrong. With the repaired programs we made and checked again, on 30 December 2026, all
published certificates of these claims: thermo of GRI-Mech 3.0 and h2o2, detailed balance and counts of the surveyed mechanisms. Nothing changed but
the texts. No file concerned has a zero A in a tested entry.

**A second list.** A second reading, of the repaired checkers, found the following. All of it is repaired, and each repair has a test.

- In a CHEMKIN file, `(+HV)` was read as a collider named HV even if SPECIES does not list HV. The reaction then had a VERIFIED jump of ln Kc, while the output said
  that reactions with a photon are left out. Such a line is now an error. If SPECIES lists HV, it is an ordinary collider.
- The options in a certificate for detailed balance or a count (which lines are left out, how the thermo file is read) were tested only in the first record. A later record could say
  `3.0000000000000001` or `true` where a line number belongs. We know of no false verdict from this.
- With truncated digits, a bound that the values approach but do not reach was refused as REFUTED. It is now accepted. Such a record has `equal_to_bound` in place of
  `below_bound_by`, also for cp/R > 0 where cp/R is exactly 0. The checker refuses the old form with a depth of 0.
- Valid files were refused: a continuation card of the elements with a 1 in column 80 (an internal error), and a first species named like `2A` without a line of default temperatures.
- A number with thousands of digits, in a certificate or an input file, ended the program with an internal error. It is now refused.
- In a YAML file, `composition: {H: 1, h: 2}` was read as H = 2. An element given twice is now an error.
- Texts said more than was shown. A message said that a bound fails where the checker could only not certify it, and the output did not say what its two counts of gases are for,
  that a line with non-integer coefficients is tested as formal mass action, or which polynomial is used at Tmid.

The text of the assumptions for detailed balance changed again, so its older certificates are refused once more.

On 30 December 2026 we ran search and checker for all 13 surveyed mechanisms with the code before and after the repairs of this second list, and compared every value of the output.
We ran the thermo claims with both ways of rounding, detailed balance on 500 to 2000 K with factor 2, and its counts at 500, 1000, 1500 and 2000 K with factors 2, 10 and 1000.
Only texts changed: no verdict, number or count. For detailed balance and counts there are certificates to compare for five mechanisms only: LLNL H2, DLR, LLNL n-heptane,
LLNL isooctane and CRECK. Five others (Galway hydrogen, Galway NOx, San Diego, GRI-Mech 3.0 and AramcoMech 3.0) have no reaction to test. For FFCM-1, ethanol and JetSurF 2.0 the
balance programs refuse the thermo file as it stands, before and after. No reaction was left out by an option in this comparison.

The published runs that do leave reactions out are three for LLNL n-heptane: detailed balance without 19 lines, and detailed balance and a count without the placeholder rates.
`tools/recheck.py --all` repeats them. It compares the published numbers of thermo, detailed balance, counts and the collision limit with a new run. With the repaired code all 36 runs
came out the same. The collision checkers in that run did not have the repairs after their third reading yet.

What the checkers still do not decide is listed for [thermo](gri30-thermo.md#what-the-checker-does-not-decide) and for
[detailed balance](detailed-balance.md#what-stays-undecided). In these cases the answer is UNKNOWN or a refusal.

## Repaired: a rate printed as zero in the collision claims (30 December 2026)

`chemcert.collision_total_check` and `chemcert.collision_check` had the fault of the zero A too (first point under detailed balance), for "within digits" only. A zero
printed without an exponent, such as `0.`, stands for an interval and can be negative; one with an exponent, such as `0E0`, is exact. The answers with the numbers as
printed were right.

- A line of A + B with A printed as `0.` was dropped from the sum. In a mechanism made for the test, one line has 1.5 times the limit at 1000 K and a second one is
  `0. 6. 0.`, so its rate can be anything between -0.5 T^6 and 0.5 T^6. The sum was called complete and REFUTED within digits, at least 1.505 times the limit at 900 K. With values that
  round to the printed ones it can be below the limit.
- One rate constant printed as several DUPLICATE lines had the same fault, if one of them has such an A.
- A + B + M with such an A, and such a REV rate on a falloff line, were left out of the sum without a word, and the sum was called complete.

Now such a line counts as any other: it adds nothing to the sum as printed, it is an interval within the digits, and the certificate names it. Only an exact zero is still
dropped. The text of the assumptions did not change. An old certificate that leaves out such a line is refused, because its list of lines is no longer the right one.

**Our published results.** None is concerned. In the 13 surveyed mechanisms no A of a forward, REV or PLOG rate, DUPLICATE lines included, is a zero without an exponent. We counted this twice, with our reader and
with a text search of the files that does not use it. The only zeros have an exponent: 412 REV rates in the heptane mechanism and 658 in the isooctane mechanism.
With the repaired programs we made and checked again, on 30 December 2026, every case of `tools/recheck.py`. All published values came out the same.

## The claims
