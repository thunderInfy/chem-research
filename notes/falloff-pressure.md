# Falloff lines at finite pressure: what could be said, and is it worth it?

*Sections 1 to 5 are a scoping note of 29 December 2026, written before any checker was changed. On 30 December both statements below were
built into the collision check; the results are in [Now certified](#now-certified). Proven = on paper, below, and read four times, each time by a
language model ([details](#what-was-not-tested)). Float = a number from a program on a grid, not certified.*

For a falloff line (LOW, alone or with TROE or SRI) the collision check tests only the printed kinf(T)
([collision-limit.md](collision-limit.md#falloff-lines-what-is-tested)). Two statements about the rate itself would say more:

- **(U)** k(T, P) <= F k_lim(T) at every T in the range, at every pressure and in every mixture.
- **(W)** At this T, this pressure and this mixture k(T, P) > F k_lim(T). A witness: one point is enough.

## 1. The bounds, on paper

### The formulas and their source

    k = kinf Pr/(1 + Pr) F,    Pr = k0 [M]/kinf,    [M] = sum of efficiency_i times concentration_i
    TROE   log10 F = L/(1 + y^2),  L = log10 Fcent,  y = x/(N - 0.14 x),  x = log10 Pr + C,  C = -0.4 - 0.67 L,  N = 0.75 - 1.27 L
           Fcent = (1 - a) exp(-T/T***) + a exp(-T/T*) + exp(-T**/T), the last term only if a fourth number is printed
    SRI    F = d T^e B^X,  B = a exp(-b/T) + exp(-T/c),  X = 1/(1 + (log10 Pr)^2);  d = 1 and e = 0 if not printed
    LOW alone  F = 1

They are in the CHEMKIN-II manual [1], section III, "Pressure-Dependent Fall-off Reactions", pp. 22-24: k0 and kinf in Eqs. (60) and (61), k
in (62), Pr in (63), TROE in (64) to (68), SRI in (69) and (70). The manual of the CHEMKIN Collection 2000 [2], pp. 32-34, has
the same as Eqs. (65) to (75). Cantera 3.2.0 [3] computes the same with three additions: it replaces Fcent by 1e-300 where it is smaller,
reads T*** = 0 or T* = 0 as a term exp(-infinity) = 0, and leaves the third term out if T** = 0. `B` is our letter; the
manuals use b for the second SRI number only.

Where these have no value we fix one, at a given T; these are conventions of our claims: k = 0 at [M] = 0 and for k0 = 0, where log10 Pr is not defined; F = 1 at the pole of y,
where N = 0.14 x and x is not 0; for N = x = 0, where y is 0/0, the value that F has at every other x. SRI needs c != 0, TROE needs T*** != 0 and T* != 0.

### One line, forward

**Proposition 1 (proven).** Let T be fixed, kinf > 0 and k0 >= 0 (so A > 0 in both printed constants, or A = 0 in LOW), and let no efficiency be
negative. Then for every [M] >= 0

    LOW alone                       k <= kinf
    TROE, Fcent > 0                 k <= kinf max(1, Fcent)
    SRI, c != 0, B >= 0, d >= 0     k <= kinf d T^e max(1, B)

*Proof.* Pr >= 0, so 0 <= Pr/(1 + Pr) < 1. At Pr = 0 k = 0. For Pr > 0:
TROE: y is a real number, so 1/(1 + y^2) is in (0, 1] and log10 F lies between 0 and L. Where N = 0.14 x, y has a pole; there |y| -> infinity from both
sides, so F -> 1, and the bound holds for the continuous extension and for any program that gets 1 there. If N = 0.14 x holds
at x = 0, then N = 0, Fcent = 10^(75/127) (about 3.895), and y = -1/0.14 for every other x: F is the constant Fcent^(49/2549), between 1 and Fcent,
because 1/(1 + 1/0.14^2) = 49/2549. SRI: X is in (0, 1], so B^X lies between 1 and B. (For B = 0, B^X = 0.) QED.

**Two negative A.** For kinf < 0 and k0 <= 0 still Pr >= 0, and the factors of kinf keep their bounds. So for LOW and TROE k <= 0. For SRI with
B >= 0 the sign of the product kinf d decides: whatever the signs of kinf and d, k <= max(0, kinf d) T^e max(1, B). Example with B = 1, e = 0:
kinf = k0 = d = -1 gives k = +1/2 at [M] = 1; the bound is 1, not 0.

The bound does not contain [M]. So it holds for every pressure, every mixture and every set of efficiencies >= 0 at once. Our reader refuses a
negative efficiency. With all efficiencies 0, k = 0 and the bound is true but useless.

**When a condition fails** (each row supposes that the other conditions hold):

| Case | What happens |
|---|---|
| A of kinf and of k0 have opposite signs | Pr < 0 for [M] > 0. TROE, SRI: the logarithm is not defined. LOW alone: k has a pole at Pr = -1 and is as large as one likes near it, if some efficiency is > 0. No bound |
| both A negative | LOW, TROE: the bound is 0. SRI: max(0, kinf d) T^e max(1, B), so k can be positive if d < 0. For LOW and TROE, and for SRI with d >= 0, k <= 0, so such a line has a physical meaning only as part of a DUPLICATE sum, or where its rate is zero (d = 0, for example) |
| A = 0 in kinf | Pr is a division by zero. Not tested today either |
| Fcent <= 0 (possible for a outside [0, 1]) | not defined as printed. In Cantera's reading Fcent = 1e-300, so the bound is kinf for kinf > 0 and 0 for kinf < 0 |
| T*** = 0 or T* = 0 | not defined as printed. In Cantera's reading that term is 0. With both 0 and no third term the bound is kinf for kinf > 0, and 0 for kinf < 0, in every reading in which the two terms add up to at most 1 and to more than 0, or are replaced by a small positive number as in Cantera |
| T** = 0 | as printed the term is exp(0) = 1, so Fcent is between 1 and 2 if a is in [0, 1] and T***, T* > 0; otherwise it can lie outside. In Cantera's reading the term is absent. The two bounds can differ or coincide. The larger covers both |
| SRI with B < 0 | B^X is not real at every Pr (X = 1 at Pr = 1 is harmless, X = 1/2 at Pr = 10 is not). No bound |
| SRI with c = 0 | not defined as printed. No bound |
| SRI with d < 0 | k <= 0 if kinf > 0. For kinf < 0 see "both A negative" |

### How sharp?

**Proposition 2 (proven).** Let the conditions of Proposition 1 hold, let k0 > 0, and let [M] take every value > 0.

- LOW alone: the supremum over [M] is kinf, not reached.
- TROE with Fcent <= 1: F = 1 at log10 Pr = N/0.14 - C, rounded 5.757 - 8.401 L (a program must use N/0.14 - C: for a very small Fcent the rounded numbers
  miss the pole). It is at least 403/70, so k = kinf/(1 + 1/Pr) >= (1 - 1.8e-6) kinf. The bound kinf is
  sharp to two parts in a million, although for Fcent < 1 k goes to the smaller kinf Fcent^(49/2549) for [M] -> infinity.
- TROE with Fcent > 1, N != 0: F = Fcent only at x = 0, where Pr = 10^-C = 10^0.4 Fcent^0.67. There k = kinf Fcent Pr/(1 + Pr), so the bound is too large
  by a factor of at most 1 + 10^-0.4 Fcent^-0.67 < 1 + 0.399 Fcent^-0.67 < 1.40.
- TROE with N = 0 (Fcent about 3.895): F = Fcent^(49/2549) for every Pr, so the bound is too large by the factor Fcent^(2500/2549), about 3.795.
- SRI with 0 < B <= 1 and d > 0: F -> d T^e for Pr -> infinity, so the bound is the supremum. (B = 0 gives k = 0, far below the bound.)
- SRI with B > 1 and d > 0: F is largest at Pr = 1, where Pr/(1 + Pr) = 1/2. The bound is too large by a factor of at most 2.

So for one line with Fcent <= 1, k0 > 0 and an [M] that can take every value, (U) at F is the statement we already prove for kinf, up to 2e-6. **And if kinf > (1 + 2e-6) F k_lim, then some [M] exists with
k > F k_lim** (LOW and TROE; for Fcent > 1 because F >= 1), since (1 + 2e-6)(1 - 1.8e-6) > 1. The excess is relative to F k_lim. It needs k0 > 0,
a mixture with an efficiency that is not 0, and one line that exceeds the margin alone, while the other terms of its sum, if any, add up to >= 0 at
that [M]. **A sum of several kinf above F k_lim does not imply it**, whatever the excess, because the lines can have their maxima at different [M]. Example: F k_lim = 1,
two TROE lines with kinf = 0.501 and T*** = T* = T, so Fcent = exp(-1), and Pr1 = 1e100 Pr2 in the same gas. The sum of the kinf is 1.002. If Pr2 < 0.1, k < 0.55;
otherwise F1 <= exp(-1/65) and k < 0.501 (1 + exp(-1/65)) < 0.995. It is not true for SRI either,
where d T^e can be small. Under these conditions, the excess of 2e-6 included, REFUTED for kinf is about the formula too; what is open is
only whether that [M] is one that occurs. This holds for one line that exceeds the margin alone, not for a sum of lines, and for an [M] that is only shown to exist. At the TROE maximum for Fcent < 1 Pr is above 5e5, which can be an absurd pressure. With a smaller
excess and Fcent < 1, k can stay below F k_lim at every [M].

**(U) can be true and stay undecided:** for Fcent > 1 or B > 1, inside the factors above (1.40, or 3.795 at N = 0; 2). The supremum of a function of one variable
Pr could be bounded piece by piece, which would close the gap at the price of a second variable. DUPLICATE lines can add another gap, next.

### Several lines, the reverse direction

*DUPLICATE lines, or lines with the same reactants and products:* k is a sum, so the sum of the bounds bounds it. It need not be sharp:
the maxima can be at different Pr, and lines with different efficiencies see different [M]. A duplicate with two negative A has the bound 0 for LOW and TROE,
and max(0, kinf d) T^e max(1, B) for SRI.

*Reverse from thermo:* k_r = k_f/Kc, and Kc depends on T only. So all bounds and all statements on sharpness hold with kinf/Kc in place of kinf. Pr is always formed with the
printed forward kinf and k0.

*REV on a falloff line:* the CHEMKIN manuals do not allow it. "LT or REV given for a fall-off reaction" is in the list of errors
of the Interpreter ([1], p. 44; the same in [2], section 4.4.4.5). Cantera's converter accepts it and makes the reverse a separate
reaction with the REV rate alone, without the falloff factor. In that reading k_r has no pressure and today's test is already (U). A
program that multiplied a positive REV rate by Pr/(1 + Pr) F would need the factor max(1, Fcent) for TROE and, if d >= 0, d T^e max(1, B) for SRI.
For any signs of REV and d the SRI bound is max(0, REV d) T^e max(1, B); for LOW and TROE the first factor is max(0, REV). Such a program also needs
the forward Pr and F to be defined. We take Cantera's reading, direction by direction. *Forward:* the line is a falloff line like any other, and (U) and (W) use its formula.
*REV:* the printed rate is tested alone, for this channel only. If it is not zero, the reverse channel has no bound U_j in our program, so the pair of its
reactants gets no (U); the forward channel of the same line keeps its bound, and its pair can have a (U). (W) counts the REV rate as it stands, also where the
efficiency of the gas is 0. A REV rate with an exact zero as A (`0E0`) is no rate and is left out of both. One with a zero without an exponent (`0.`) is treated like one that is not zero:
it has no (U), and (W) counts it with the printed value, 0. No falloff line in the 13 files has a REV line ([our count](survey.md#correction-29-december-2026-falloff-lines)).

### All reactions of A + B

**Proposition 3 (proven).** Let the plain and PLOG channels of a pair be as in the sum we test today (with every printed PLOG rate
positive), and let k_j <= U_j(T) be the bounds above for its (+M) channels. If main(T, P) + sum U_j(T) <= F k_lim(T) at every
pressure printed in any PLOG line of the pair (the union over all of them), then the total is <= F k_lim at every pressure and in every mixture. With no
PLOG line main does not depend on P, and the condition is tested once; it is not empty. Expressions that a PLOG line has at the same pressure are
added before the logarithm is taken.

*Proof.* sum U_j does not depend on P. main is convex in ln P between neighbouring printed pressures and constant outside
([why](collision-limit.md#plog-rates-at-every-pressure)), and stays so with a constant added. So main + sum U_j is largest at a printed pressure, and it is at least the
total, whatever [M] each line sees. Without PLOG the sum is one number at each T. QED.

A plain channel may have a negative A; nothing in the proof needs its sign. The result is VERIFIED only: a sum of
bounds above F k_lim refutes nothing. What still keeps a pair from being complete:

- A + B + M without PLOG: if the net slope of these terms in [M] is positive in some mixture, they grow without limit and (U) is false. A bound would need
  a largest pressure in the claim. With negative A or efficiencies 0 the slope can be 0 or negative; Proposition 3 does not cover that.
- (+M) without LOW, HIGH, Chebyshev, and a falloff line for which a condition above fails.
- Directions with no testable rate: a reverse rate from thermo whose line does not balance or whose thermo data are missing or end inside the range;
  FORD or RORD orders that differ from mass action. A forward rate needs neither balance nor thermo polynomials: `H+H=>H` is tested as printed. The thermo entries of the two
  reactants are needed for any test, because their composition gives the masses in k_lim.

### The draft we started from

It said F <= max(1, Fcent), so k <= kinf max(1, Fcent), and F <= d T^e max(1, b). Both are right under the conditions above. What it did not say:
the b is the bracket B and not the SRI number b; d >= 0 and B >= 0 are needed; for T** = 0 the bound can depend on the reading; and for
Fcent <= 1 the bound is reached to 2e-6 (relative), so for one line of this kind, with k0 > 0, (U) says nothing that kinf does not, except if the largest
kinf/k_lim exceeds F by less than that margin. For several
lines the sum of the bounds need not be reached: they need not come near their bounds at the same [M].

### What a checker must test before it uses a bound

At every T of the range, with certified comparisons. If a test fails or stays open, there is no VERIFIED.

Assumed throughout: T > 0; [k_lim as defined](collision-limit.md#method), a model; mass action for Kc; the thermo coefficients for low T up to and including Tmid, those for
high T above it; ln k of a PLOG line linear in ln P and constant beyond the first and the last pressure, without the CHEMKIN rule that uses a printed rate unchanged
within 1% of its pressure; and M on both sides of a PLOG line as a label. A range that starts exactly at a Tmid has the data for low T at that one point, so the point
is tested by itself. Which species a line changes is decided by its net coefficients.

1. Compared with F k_lim is the sum of all plain and PLOG rates and all bounds U_j, at each printed pressure of any PLOG line of the pair.
   With no PLOG line it is the same sum, once per T. The rate of a falloff line at some [M] is never used in place of U_j.
2. Channels: rates without pressure, PLOG, and falloff lines with a bound above. Each is counted once, duplicates too. Any other channel
   (A + B + M, HIGH, Chebyshev, no testable rate, ...) means no verdict. For a reverse rate from thermo Kc is defined and > 0, and divides U_j too.
3. Falloff: kinf is not 0, k0/kinf >= 0, and no efficiency is negative. The program asks for k0/kinf > 0: it gives a line with LOW = 0 no bound, although k = 0
   there by our convention. That loses verdicts and makes none false. REV: see above. The bounds U_j with their signs: LOW max(0, kinf);
   TROE max(0, kinf) max(1, Fcent); SRI max(0, kinf d) T^e max(1, B).
4. TROE: T*** and T* are not 0, and Fcent > 0, tested on the sum itself. A printed T** = 0 has two readings, a term 1 or none. Fcent > 0 is needed
   in both, and the larger of the two bounds is taken. (`TROE /2 10000 500 0/` at 1000 K is positive with the term and negative without it.) Cantera's 1e-300 is not used.
   N = 0 needs no special case, and must never be decided by "nearly 0".
5. SRI: c is not 0 and B >= 0. The program asks for B > 0, so a line whose B touches 0 in the range gets no bound, although it holds. That is cautious too.
6. PLOG: each printed pressure is > 0, and the summed rate of each PLOG line is positive at each of its own pressures. This is for upper bounds, between
   the pressures too. A lower bound at one P and T needs a positive sum there of the entries that each PLOG line takes at P: ln k has no value otherwise.
7. The 2e-6 of Proposition 2 is no tolerance for VERIFIED, and a bound above F k_lim refutes nothing.

## 2. What we expect, written before the program ran

Known before: the certified verdicts on kinf (562 directions; REFUTED at F = 1: 29 on 500-2000 K, 35 on 300-2500 K), and that Finf is at most
1.058, so Fcent is at most about 19; Finf > 1 occurs on 123 lines of JetSurF, 3 of CRECK, 2 each of AramcoMech 3.0 and FFCM-1.

1. *(U), single directions.* At F = 1 at least 95 % of the kinf-VERIFIED directions pass the bound. Those that fail are the DLR lines whose
   last three TROE numbers are 0 (8 lines, no defined Fcent; the text gave one first number for all, [corrected](#correction-30-december-2026-the-troe-numbers-of-eight-dlr-lines)) and at most 10 of JetSurF, because of Fcent > 1. Among them JetSurF 4799r on 300-2500 K.
2. *(W).* Of the kinf-REFUTED directions about a third exceed k_lim at 1 atm already, and about two thirds at 100 atm. Lines between large
   radicals pass first. Pure N2 changes little, because its efficiency is mostly 1.
3. *Sums.* About three quarters of the 519 sums with (+M) become complete for every pressure; the others keep an A + B + M. More than 90 % of the
   new complete sums are VERIFIED at F = 1.
4. *Recommendation.* Probably U for the sums, because it turns "in the limit P -> 0" into "at every pressure", and little from U for
   single directions.

## 3. Results

Everything in this section is **float**: a grid of 1 K and floating-point numbers, from
[`falloff.py`](../experiments/survey1/falloff.py), stored in `results/falloff.json`. Nothing here is certified. The one tie to certified
numbers: on both ranges and in all 13 mechanisms the program finds the same REFUTED directions and sums for kinf as the checkers.

Where Fcent is not defined as printed there are two readings: *printed* (no bound) and *Cantera* (T*** = 0 or T* = 0 makes the term 0,
Fcent is at least 1e-300, T** = 0 means no third term). The counts are for *printed* unless we say otherwise.

### Single directions: is the bound at most F k_lim?

562 directions with a kinf verdict on each range. "kinf" is what we certify today.

| Range / K | | F = 1 | F = 2 | F = 10 | F = 100 |
|---|---|---|---|---|---|
| 500-2000 | kinf not above | 533 | 541 | 550 | 555 |
| | bound not above, printed | 526 | 534 | 541 | 547 |
| | bound not above, Cantera | 533 | 541 | 548 | 554 |
| 300-2500 | kinf not above | 527 | 532 | 538 | 541 |
| | bound not above, printed | 520 | 525 | 531 | 534 |
| | bound not above, Cantera | 526 | 531 | 538 | 541 |

So 526 of 533 and 520 of 527 kinf-VERIFIED directions would be VERIFIED at F = 1 for every pressure. The others, at any of the four F:

| Direction | Range / K | fails at F = | kinf / k_lim | bound / k_lim | largest over T and [M] | Reason |
|---|---|---|---|---|---|---|
| DLR 451f, 492f, 570f, 574f, 586r, 686r | both | all | not above 1 | none | | Fcent undefined, `TROE/x 0 0 0/` with x = 0.500, 0.60, 0.36, 0.500, 0.45, 0.350 ([corrected](#correction-30-december-2026-the-troe-numbers-of-eight-dlr-lines)) |
| DLR 728r | 500-2000 | all | 0.464 | none | | the same |
| DLR 728r | 300-2500 | 10, 100 | 2.91 | none | | the same |
| JetSurF 4799r | 300-2500 | 1, 2 | 0.9968 | 5.51 | 4.89 | Fcent > 1 |
| JetSurF 4172r | 500-2000 | 10 | 5.84 | 14.9 | 12.3 | Fcent > 1 |
| JetSurF 4522r | 500-2000 | 10 | 3.61 | 17.3 | 15.2 | Fcent > 1 |
| JetSurF 4507r | 500-2000 | 100 | 49.8 | 127 | 105 | Fcent > 1 |

DLR 433f, the eighth line of this kind, is above 100 with kinf alone. In all four JetSurF cases the largest value over T and [M] is
above F k_lim too, so there (U) is false in the float estimate, not only out of reach of the bound.

**JetSurF 4799r** (C2H5 + CH3-2-C4H5-13 (+M) => CH3-3-TAXC6H10 (+M), the reverse of a printed line) is the one direction whose certified answer
at F = 1 reads differently for the rate: kinf is VERIFIED on 300-2500 K, but at 300 K k is 1.04 k_lim at each of our five pressures.

A caution: JetSurF 1961r has commas between its TROE numbers. The float program reads them, the checkers' reader does not. As the checkers
are, that direction would get no U, and each count in the rows "bound not above" would be one lower (525 and 519 at F = 1).

### kinf-REFUTED directions: from which pressure on?

Pressure is a choice of mixture as well. We take [M] = P/RT, that is, all efficiencies 1; and, as a second case, pure N2 with its printed
efficiency. Number of directions with k > k_lim somewhere in the range, of those REFUTED for kinf at F = 1:

| Range / K | kinf | 0.01 atm | 0.1 atm | 1 atm | 10 atm | 100 atm | some pressure |
|---|---|---|---|---|---|---|---|
| 500-2000 | 29 | 13 | 15 | 20 | 20 | 21 | 28 |
| 300-2500 | 35 | 21 | 25 | 25 | 25 | 26 | 33 |

Pure N2 gives the same counts. In fact it changes no number except in DLR, where N2 has efficiency 0.4: DLR 611r is then 0.4 times as large
and passes k_lim at 29 atm instead of 12.

All of them, k/k_lim with the T of the maximum over the range in K. Bold: above 1. "f" and "r" are the two directions of the
printed line. Last column: the first crossing that our scan found. It samples P from 1e-6 atm upwards in steps of 0.05 in log10 P, each time on the 1 K grid, takes the
first P with k above k_lim at some T, and narrows down the last step by bisection. It is not proved that k is nowhere above k_lim at a lower pressure. It uses the ideal-gas
law, so values above some 100 atm are only a measure of how far away the limit is.

**500-2000 K**

| Mechanism | line | direction | printed kinf | 0.01 atm | 0.1 atm | 1 atm | 10 atm | 100 atm | first sampled crossing (atm) |
|---|---|---|---|---|---|---|---|---|---|
| San Diego | 358r | `2 C2H5(+M)=>C4H10(+M)` | 9.15 (500) | **9.1 (500)** | **9.13 (500)** | **9.15 (500)** | **9.15 (500)** | **9.15 (500)** | <= 1e-6 |
| GRI-Mech 3.0 | 78f | `CH2+H(+M)=>CH3(+M)` | 1.1 (500) | 2.97e-04 (500) | 0.00283 (500) | 0.025 (500) | 0.157 (500) | 0.445 (500) | 6.1e+03 |
| LLNL ethanol | 211r | `c2h5+oh(+M)=>c2h5oh(+M)` | 3.45 (817) | **1.44 (514)** | **2.45 (540)** | **2.94 (589)** | **3.17 (640)** | **3.3 (685)** | 0.004 |
| LLNL ethanol | 355r | `ch2+co(+M)=>ch2co(+M)` | 2.73 (500) | 0.756 (500) | **2.16 (500)** | **2.66 (500)** | **2.72 (500)** | **2.73 (500)** | 0.015 |
| DLR | 433f | `H+O2(+M)=>HO2(+M)` | 382 (500) | not defined | not defined | not defined | not defined | not defined | - |
| DLR | 611r | `CH3+H(+M)=>CH4(+M)` | 3.57e+23 (500) | 8.55e-04 (649) | 0.00855 (649) | 0.0854 (649) | 0.854 (649) | **8.54 (649)** | 12 |
| JetSurF 2.0 | 4152r | `C2H5+CH2-3-1C6H10(+M)=>C3H7-3-TAX1C6H10(+M)` | 9.61 (2000) | 0.178 (2000) | 0.583 (2000) | **1.39 (2000)** | **2.55 (2000)** | **3.83 (2000)** | 0.38 |
| JetSurF 2.0 | 4172r | `C6H10-12+nC3H7(+M)=>C2H5-4-SAX1C7H12(+M)` | 5.84 (500) | **5.77 (500)** | **5.84 (500)** | **5.86 (500)** | **5.88 (500)** | **5.89 (500)** | 3.4e-05 |
| JetSurF 2.0 | 4507r | `C2H5+C6H10-12(+M)=>C2H5-2-SAX1C6H10(+M)` | 49.8 (500) | **49.2 (500)** | **49.7 (500)** | **50 (500)** | **50.1 (500)** | **50.2 (500)** | 3.5e-06 |
| JetSurF 2.0 | 4522r | `C5H8-14+nC3H7(+M)=>S4XC8H15(+M)` | 3.61 (500) | 0.144 (500) | **1.05 (500)** | **3.37 (500)** | **3.98 (500)** | **3.83 (500)** | 0.093 |
| n-heptane | 765f | `C2H+H(+M)=>C2H2(+M)` | 176 (500) | 0.0232 (500) | 0.221 (500) | **1.97 (500)** | **13.8 (500)** | **47.6 (500)** | 0.48 |
| n-heptane | 793r | `C2H5+OH(+M)=>C2H5OH(+M)` | 1.35 (2000) | 0.115 (704) | 0.245 (801) | 0.388 (930) | 0.524 (1064) | 0.65 (1200) | 2.1e+05 |
| n-heptane | 948r | `CH3+CH3O(+M)=>CH3OCH3(+M)` | 65.5 (500) | 4.01e-04 (778) | 0.00355 (775) | 0.0288 (766) | 0.196 (747) | 0.98 (711) | 1e+02 |
| n-heptane | 1585r | `2 C2H5(+M)=>C4H10(+M)` | 27.6 (500) | **27.4 (500)** | **27.5 (500)** | **27.6 (500)** | **27.6 (500)** | **27.6 (500)** | <= 1e-6 |
| n-heptane | 1589r | `CH3+NC3H7(+M)=>C4H10(+M)` | 5.61e+03 (500) | **5.58e+03 (500)** | **5.6e+03 (500)** | **5.61e+03 (500)** | **5.61e+03 (500)** | **5.61e+03 (500)** | <= 1e-6 |
| n-heptane | 2277r | `CH3+IC3H7(+M)=>IC4H10(+M)` | 2.85 (500) | **2.85 (500)** | **2.85 (500)** | **2.85 (500)** | **2.85 (500)** | **2.85 (500)** | <= 1e-6 |
| AramcoMech 3.0 | 786r | `CH2OH+H(+M)=>CH3OH(+M)` | 1.22 (500) | 7.65e-05 (531) | 7.61e-04 (530) | 0.00749 (526) | 0.0688 (503) | 0.427 (500) | 1.3e+03 |
| AramcoMech 3.0 | 1397f | `C2H+H(+M)=>C2H2(+M)` | 176 (500) | 0.0232 (500) | 0.221 (500) | **1.97 (500)** | **13.8 (500)** | **47.6 (500)** | 0.48 |
| AramcoMech 3.0 | 3364r | `C2H5+CH2OH(+M)=>NC3H7OH(+M)` | 1.04 (500) | 0.893 (500) | 0.973 (500) | **1.01 (500)** | **1.03 (500)** | **1.04 (500)** | 0.45 |
| AramcoMech 3.0 | 3563r | `CH3+NC3H7(+M)=>C4H10(+M)` | 4.36 (500) | **4.35 (500)** | **4.36 (500)** | **4.36 (500)** | **4.36 (500)** | **4.36 (500)** | <= 1e-6 |
| iso-octane | 807f | `C2H+H(+M)=>C2H2(+M)` | 176 (500) | 0.0232 (500) | 0.221 (500) | **1.97 (500)** | **13.8 (500)** | **47.6 (500)** | 0.48 |
| iso-octane | 835r | `C2H5+OH(+M)=>C2H5OH(+M)` | 1.35 (2000) | 0.115 (704) | 0.245 (801) | 0.388 (930) | 0.524 (1064) | 0.65 (1200) | 2.1e+05 |
| iso-octane | 990r | `CH3+CH3O(+M)=>CH3OCH3(+M)` | 65.5 (500) | 4.01e-04 (778) | 0.00355 (775) | 0.0288 (766) | 0.196 (747) | 0.98 (711) | 1e+02 |
| iso-octane | 1627r | `2 C2H5(+M)=>C4H10(+M)` | 27.6 (500) | **27.4 (500)** | **27.5 (500)** | **27.6 (500)** | **27.6 (500)** | **27.6 (500)** | <= 1e-6 |
| iso-octane | 1631r | `CH3+NC3H7(+M)=>C4H10(+M)` | 5.61e+03 (500) | **5.58e+03 (500)** | **5.6e+03 (500)** | **5.61e+03 (500)** | **5.61e+03 (500)** | **5.61e+03 (500)** | <= 1e-6 |
| iso-octane | 2319r | `CH3+IC3H7(+M)=>IC4H10(+M)` | 2.85 (500) | **2.85 (500)** | **2.85 (500)** | **2.85 (500)** | **2.85 (500)** | **2.85 (500)** | <= 1e-6 |
| CRECK | 389r | `CH2OH+H(+M)=>CH3OH(+M)` | 1.17 (500) | 7.40e-05 (533) | 7.37e-04 (532) | 0.00724 (528) | 0.0664 (504) | 0.412 (500) | 1.7e+03 |
| CRECK | 2197r | `CH3+NC3H7(+M)=>NC4H10(+M)` | 1.69 (547) | **1.68 (542)** | **1.68 (544)** | **1.69 (545)** | **1.69 (546)** | **1.69 (547)** | <= 1e-6 |
| CRECK | 24620r | `H+RXYLENE(+M)=>XYLENE(+M)` | 1.4 (500) | **1.36 (500)** | **1.38 (500)** | **1.39 (500)** | **1.39 (500)** | **1.39 (500)** | <= 1e-6 |

**300-2500 K**

| Mechanism | line | direction | printed kinf | 0.01 atm | 0.1 atm | 1 atm | 10 atm | 100 atm | first sampled crossing (atm) |
|---|---|---|---|---|---|---|---|---|---|
| San Diego | 242r | `CH2OH+CH3(+M)=>C2H5OH(+M)` | 19.7 (300) | **19.7 (300)** | **19.7 (300)** | **19.7 (300)** | **19.6 (300)** | **19.6 (300)** | <= 1e-6 |
| San Diego | 325r | `C2H5+CH3(+M)=>C3H8(+M)` | 9.56 (300) | **9.55 (300)** | **9.56 (300)** | **9.56 (300)** | **9.56 (300)** | **9.55 (300)** | <= 1e-6 |
| San Diego | 358r | `2 C2H5(+M)=>C4H10(+M)` | 1.02e+04 (300) | **1.02e+04 (300)** | **1.02e+04 (300)** | **1.02e+04 (300)** | **1.02e+04 (300)** | **1.02e+04 (300)** | <= 1e-6 |
| GRI-Mech 3.0 | 78f | `CH2+H(+M)=>CH3(+M)` | 1.23 (300) | 7.75e-04 (300) | 0.00731 (300) | 0.0611 (300) | 0.296 (300) | 0.699 (300) | 5.5e+02 |
| LLNL ethanol | 97r | `ch2(s)+h2o(+M)=>ch3oh(+M)` | 150 (300) | **122 (300)** | **144 (300)** | **148 (300)** | **149 (300)** | **150 (300)** | 4.7e-06 |
| LLNL ethanol | 211r | `c2h5+oh(+M)=>c2h5oh(+M)` | 3.45 (817) | **1.44 (514)** | **2.45 (540)** | **2.94 (589)** | **3.17 (640)** | **3.3 (685)** | 0.004 |
| LLNL ethanol | 355r | `ch2+co(+M)=>ch2co(+M)` | 624 (300) | **624 (300)** | **624 (300)** | **624 (300)** | **624 (300)** | **624 (300)** | <= 1e-6 |
| DLR | 433f | `H+O2(+M)=>HO2(+M)` | 431 (300) | not defined | not defined | not defined | not defined | not defined | - |
| DLR | 611r | `CH3+H(+M)=>CH4(+M)` | 3.75e+23 (398) | 8.55e-04 (649) | 0.00855 (649) | 0.0854 (649) | 0.854 (649) | **8.54 (649)** | 12 |
| DLR | 728r | `CH3+HCO(+M)=>CH3HCO(+M)` | 2.91 (300) | not defined | not defined | not defined | not defined | not defined | - |
| JetSurF 2.0 | 4152r | `C2H5+CH2-3-1C6H10(+M)=>C3H7-3-TAX1C6H10(+M)` | 37.8 (2500) | 0.465 (2500) | **1.33 (2500)** | **3.05 (2500)** | **5.71 (2500)** | **9.07 (2500)** | 0.051 |
| JetSurF 2.0 | 4172r | `C6H10-12+nC3H7(+M)=>C2H5-4-SAX1C7H12(+M)` | 2.46e+04 (300) | **2.59e+04 (300)** | **2.58e+04 (300)** | **2.58e+04 (300)** | **2.57e+04 (300)** | **2.57e+04 (300)** | <= 1e-6 |
| JetSurF 2.0 | 4507r | `C2H5+C6H10-12(+M)=>C2H5-2-SAX1C6H10(+M)` | 4.50e+05 (300) | **4.73e+05 (300)** | **4.72e+05 (300)** | **4.72e+05 (300)** | **4.71e+05 (300)** | **4.70e+05 (300)** | <= 1e-6 |
| JetSurF 2.0 | 4522r | `C5H8-14+nC3H7(+M)=>S4XC8H15(+M)` | 780 (300) | **1.54e+03 (300)** | **6.66e+03 (300)** | **1.67e+03 (300)** | **1.16e+03 (300)** | **1.02e+03 (300)** | 4.7e-06 |
| n-heptane | 765f | `C2H+H(+M)=>C2H2(+M)` | 190 (300) | 0.139 (300) | **1.3 (300)** | **10.7 (300)** | **49 (300)** | **113 (300)** | 0.076 |
| n-heptane | 793r | `C2H5+OH(+M)=>C2H5OH(+M)` | 1.55 (2500) | 0.115 (704) | 0.245 (801) | 0.388 (930) | 0.524 (1064) | 0.65 (1200) | 2.1e+05 |
| n-heptane | 948r | `CH3+CH3O(+M)=>CH3OCH3(+M)` | 279 (300) | 4.01e-04 (778) | 0.00355 (775) | 0.0288 (766) | 0.196 (747) | 0.98 (711) | 1e+02 |
| n-heptane | 1585r | `2 C2H5(+M)=>C4H10(+M)` | 6.60e+04 (300) | **6.59e+04 (300)** | **6.58e+04 (300)** | **6.58e+04 (300)** | **6.57e+04 (300)** | **6.57e+04 (300)** | <= 1e-6 |
| n-heptane | 1589r | `CH3+NC3H7(+M)=>C4H10(+M)` | 1.33e+09 (300) | **1.32e+09 (300)** | **1.32e+09 (300)** | **1.32e+09 (300)** | **1.32e+09 (300)** | **1.32e+09 (300)** | <= 1e-6 |
| n-heptane | 2277r | `CH3+IC3H7(+M)=>IC4H10(+M)` | 517 (300) | **515 (300)** | **515 (300)** | **515 (300)** | **514 (300)** | **514 (300)** | <= 1e-6 |
| AramcoMech 3.0 | 786r | `CH2OH+H(+M)=>CH3OH(+M)` | 196 (300) | 7.65e-05 (531) | 7.61e-04 (530) | 0.00749 (526) | 0.0688 (503) | 0.506 (443) | 2.4e+02 |
| AramcoMech 3.0 | 1397f | `C2H+H(+M)=>C2H2(+M)` | 190 (300) | 0.139 (300) | **1.3 (300)** | **10.7 (300)** | **49 (300)** | **113 (300)** | 0.076 |
| AramcoMech 3.0 | 3364r | `C2H5+CH2OH(+M)=>NC3H7OH(+M)` | 2.45 (300) | **2.34 (300)** | **2.41 (300)** | **2.44 (300)** | **2.45 (300)** | **2.45 (300)** | 2.4e-05 |
| AramcoMech 3.0 | 3563r | `CH3+NC3H7(+M)=>C4H10(+M)` | 4.36 (496) | **4.36 (494)** | **4.36 (495)** | **4.36 (496)** | **4.36 (496)** | **4.36 (496)** | <= 1e-6 |
| iso-octane | 807f | `C2H+H(+M)=>C2H2(+M)` | 190 (300) | 0.139 (300) | **1.3 (300)** | **10.7 (300)** | **49 (300)** | **113 (300)** | 0.076 |
| iso-octane | 835r | `C2H5+OH(+M)=>C2H5OH(+M)` | 1.55 (2500) | 0.115 (704) | 0.245 (801) | 0.388 (930) | 0.524 (1064) | 0.65 (1200) | 2.1e+05 |
| iso-octane | 990r | `CH3+CH3O(+M)=>CH3OCH3(+M)` | 279 (300) | 4.01e-04 (778) | 0.00355 (775) | 0.0288 (766) | 0.196 (747) | 0.98 (711) | 1e+02 |
| iso-octane | 1627r | `2 C2H5(+M)=>C4H10(+M)` | 6.60e+04 (300) | **6.59e+04 (300)** | **6.58e+04 (300)** | **6.58e+04 (300)** | **6.57e+04 (300)** | **6.57e+04 (300)** | <= 1e-6 |
| iso-octane | 1631r | `CH3+NC3H7(+M)=>C4H10(+M)` | 1.33e+09 (300) | **1.32e+09 (300)** | **1.32e+09 (300)** | **1.32e+09 (300)** | **1.32e+09 (300)** | **1.32e+09 (300)** | <= 1e-6 |
| iso-octane | 2319r | `CH3+IC3H7(+M)=>IC4H10(+M)` | 517 (300) | **515 (300)** | **515 (300)** | **515 (300)** | **514 (300)** | **514 (300)** | <= 1e-6 |
| CRECK | 389r | `CH2OH+H(+M)=>CH3OH(+M)` | 188 (300) | 7.40e-05 (533) | 7.37e-04 (532) | 0.00724 (528) | 0.0664 (504) | 0.487 (444) | 2.5e+02 |
| CRECK | 1022r | `CH2+CO(+M)=>CH2CO(+M)` | 57.2 (300) | **57.2 (300)** | **57.2 (300)** | **57.2 (300)** | **57.2 (300)** | **57.2 (300)** | <= 1e-6 |
| CRECK | 2197r | `CH3+NC3H7(+M)=>NC4H10(+M)` | 1.69 (547) | **1.68 (542)** | **1.68 (544)** | **1.69 (545)** | **1.69 (546)** | **1.69 (547)** | <= 1e-6 |
| CRECK | 19361r | `BENZYNE+H(+M)=>C6H5(+M)` | 8.9 (300) | **8.9 (300)** | **8.9 (300)** | **8.9 (300)** | **8.9 (300)** | **8.89 (300)** | <= 1e-6 |
| CRECK | 24620r | `H+RXYLENE(+M)=>XYLENE(+M)` | 1.42 (440) | **1.4 (432)** | **1.41 (435)** | **1.41 (437)** | **1.42 (438)** | **1.42 (439)** | <= 1e-6 |

The three rows "not defined" are DLR 433f and 728r, `TROE/0.5 0 0 0/` and `TROE/0.500 0 0 0/`: T*** = T* = 0, so the printed formula has no value. Until
30 December 2026 they showed 0, and the text said that Cantera's reading gives "a rate of zero". That was not exact: Cantera reads exp(-T/0) as 0 and then
replaces Fcent = 0 by 1e-300. With this floor the formula gives a positive number without meaning, 1e-237 to 1e-228 k_lim at these pressures. It comes from the
rule of the program, not from the file. In a side run
(not stored) we gave them F = 1 or a constant Fcent = 0.5, all efficiencies 1:

| Direction, range / K | reading | 1 atm | 100 atm | above 1 from | in N2 |
|---|---|---|---|---|---|
| 433f, 500-2000 | F = 1 | 7.3e-4 | 0.073 | 1378 atm | 3444 atm |
| | Fcent = 0.5 | 6.8e-4 | 0.065 | 1625 atm | 4063 atm |
| 433f, 300-2500 | F = 1 | 0.0025 | 0.25 | 396 atm | 991 atm |
| | Fcent = 0.5 | 0.0024 | 0.22 | 466 atm | 1165 atm |
| 728r, 300-2500 | F = 1 | 0.0044 | 0.38 | 345 atm | 863 atm |
| | Fcent = 0.5 | 0.0038 | 0.25 | 1404 atm | 3509 atm |

The directions fall into two groups. In 20 of 29 and 25 of 35 k passes k_lim at 1 atm or far below. These are mostly recombinations of
larger radicals and the additions in JetSurF, which reach their high-pressure limit early, but C2H + H is among them too. For the other 9 and 10,
mostly small species with H, O2, CH3 or OH, it takes about 12 atm or more, and for 8 and 9 of them more than 100 atm or a line whose formula is not defined. Several rows have the same printed numbers in more than one
mechanism (n-heptane, iso-octane and in part AramcoMech). Probably one was taken from another or both from one source, which equal numbers alone do not show. So these are not 29 or 35 independent cases.

### Sums over a pair

519 sums on each range have an A + B (+M) channel. In today's terms they are "complete for P -> 0", "incomplete" at P -> 0, or have no
main sum at all because every channel is left out. With main + bounds in their place (Proposition 3), at F = 1:

| Range / K | Today | sums with (+M) | become complete | of these VERIFIED | main > k_lim | undecided |
|---|---|---|---|---|---|---|
| 500-2000 | complete for P -> 0 | 370 | 367 | 355 | 0 | 12 |
| | incomplete | 10 | 1 | 1 | 0 | 0 |
| | no main sum | 139 | 139 | 122 | 0 | 17 |
| | together | 519 | **507** | **478** | 0 | 29 |
| 300-2500 | complete for P -> 0 | 369 | 366 | 350 | 1 | 15 |
| | incomplete | 11 | 1 | 1 | 0 | 0 |
| | no main sum | 139 | 139 | 119 | 0 | 20 |
| | together | 519 | **506** | **470** | 1 | 35 |

"Undecided": main is below and main + bounds above k_lim. The one incomplete sum that becomes complete is JetSurF H + o-C6H4, with the line 1961r with commas.
With the checkers' reader as it is, the totals are 506 and 505 complete, 477 and 469 VERIFIED.

What keeps a sum incomplete: an A + B + M without PLOG (3 of the sums complete for P -> 0), and of the 9 incomplete ones on 500-2000 K 8 times an
undefined Fcent and once missing thermo data together with an A + B + M.

**The verdicts hardly differ from what we have.** We already certify the sum with kinf in place of the bounds, as "with high-pressure
limits". At F = 1, main + bounds decides like that sum in every complete case but one, JetSurF C2H5 + CH3-2-C4H5-13 on 300-2500 K (line 4799 again). So the gain is not in the counts but in
what they mean: today's class mixes kinf with PLOG rates at a finite pressure and is not the total at any pressure; main + bounds is a bound
on the total at every pressure.

We did not compute (W) for sums.

### Expectation against result

| Expected | Found | |
|---|---|---|
| At least 95 % of the kinf-VERIFIED directions pass at F = 1 | 98.7 % on both ranges | right |
| The failures are the 8 DLR lines and at most 10 of JetSurF, with 4799r | 7 and 6 DLR directions (the rest is kinf-REFUTED); JetSurF 0 and 1, which is 4799r | right |
| A third of the kinf-REFUTED directions pass k_lim at 1 atm | 69 % and 71 % | **wrong**, by a factor of 2 |
| Two thirds at 100 atm | 72 % and 74 % | about right |
| Large radicals first, N2 changes little | yes; N2 changes only DLR | right |
| Three quarters of the sums become complete, the others keep A + B + M | 98 %; only 3 sums complete for P -> 0 keep A + B + M | **wrong**, too low |
| More than 90 % of the new complete sums VERIFIED at F = 1 | 94 % and 93 % | right |

Our first error matters for the recommendation: we had thought that most kinf refutations need pressures nobody uses.

### Check of the formulas against Cantera (tested)

[`compare_cantera_falloff.py`](../experiments/survey1/compare_cantera_falloff.py) gives Cantera 3.2.0 the numbers of all 711 falloff lines (673 TROE, 36 LOW alone, 2
SRI) and compares k at 35,400 points (T, P). Largest relative difference 7.5e-11 (JetSurF 3359, 300 K, 0.1 atm); no line is above 1e-9. The same comparison with
made-up lines, which reach the corners the mechanisms do not, gives 5.4e-11. This tests the forward formula. The bounds and the reverse direction are covered by
`tests/test_falloff.py`, with our own code only.

## 4. What the change would cost

Line counts of new code are **our estimates**, from reading the two checkers; run times are measured.

**(U) for sums.** In `collision_total_check.py` (358 lines) a class next to today's four: main + sum of bounds at every printed PLOG pressure (once if there is no PLOG line), VERIFIED or
UNKNOWN, never REFUTED. The checker must evaluate one new thing, Fcent (or B) as a ball over an interval of T, multiplied into kinf as max(1, ball). It
already evaluates both that way, by bisection, to show that they do not vanish. The certificate needs a class name and the pieces in T; no new
numbers. About 80 lines in the checker, 40 in the search, 150 in tests. New claim text, for example: "the total rate of A + B is <= F k_lim at
every T of the range, at every pressure and in every mixture, with the falloff formulas as in [1] and no negative concentration".

**(U) for single directions.** The same factor in `Ratio.at_most` of `collision_check.py` (711 lines), with its derivative or by bisection where Fcent > 1
occurs. 60 to 80 lines, 100 in tests. Once the sums have it, most of this is shared.

**(W).** A certificate item gets a witness: T, [M] as an exact number in mol/cm3 and F. [M] is the sum over efficiency times concentration, so the
witness needs no mixture; the pressure and mixture that give this [M] can be printed as a comment. The checker evaluates Pr, Fcent, F and k at one point as balls and
compares. About 50 lines, plus 50 in the search, which has our float program as a template, and 60 in tests.

**What changes with any of them.** The checkers compare the claim and the list of assumptions word for word, so every certificate has to be
made again. The certificates are not in the repository; the stored results are: 13 files `results/KEY.json`, `survey.csv`, `tools/published.json` (33 lines
name a high-pressure class) and the tables in [survey.md](survey.md). Code that knows the classes: `survey.py`, `table.py`, `compare_results.py`, `compare_cantera_totals.py`,
`tools/recheck.py`, `collision*.py`, `test_collision*.py`, `test_printed_kinf.py`. Texts: survey.md, [collision-limit.md](collision-limit.md) and the README. No
existing verdict on kinf should change; a comparison old against new has to show it.

**Run time.** Today's collision runs over all 13 mechanisms, both ranges, single directions and sums, take 842 s for the search and 370 s for the check, added over all
jobs, with two jobs at a time on our machine (measured on 29 December 2026, one run; every certificate was accepted). CRECK is the largest, with 317 s and 119 s. (U) adds
one factor to the falloff terms, about 560 directions and 519 sums on each range, and (W) one point for about 30 directions. We estimate that both together add less than a tenth. This
does not include `tools/recheck.py`, which was not run.

## 5. Recommendation

This is a judgement, not a result.

**Do (W), and (U) for the sums, in one change. Do not do (U) for single directions as work of its own.**

- *(W): yes.* It is the only one of the three that tells the reader something about the mechanisms that they cannot guess. A REFUTED for kinf is open to the objection
  that nobody reaches that limit. For 20 of 29 and 25 of 35 directions the objection fails at 1 atm; for 8 and 9 we found no rate above k_lim at any of our five pressures up to 100 atm, on a grid of 1 K. The survey
  should say which are which. It is also the cheapest: one evaluation at one point.
- *(U) for sums: yes, with less weight.* It decides almost nothing that "with high-pressure limits" does not. But it replaces a sum that is no rate at any pressure, and on which we base
  nothing, by a true statement about the total for 477 and 469 sums. We would drop the old class for VERIFIED and keep it only where the new one is UNKNOWN,
  or drop it altogether.
- *(U) for single directions: only as a by-product.* For Fcent <= 1 it is the kinf statement up to the 2e-6 of Proposition 2, and 98.7 % pass. A sentence in the claim says it as
  well: "where Fcent <= 1, this bounds k at every pressure". The exception, JetSurF 4799r, is better shown by a (W) witness.
- *If only one:* (W).

Both change the claim text, so doing them together makes the certificates once, not twice. The change should wait for the repair of input errors now under
way, because the comma line and the DLR lines with `TROE/x 0 0 0/` depend on how the reader treats such input.

## Now certified

*Added on 30 December 2026, after sections 1 to 5. The numbers in this section are certified: a search proposes them and a separate checker
proves them in ball arithmetic. The tables in section 3 are the earlier floats and stay as they were.*

Two claims are new in the certificates of the collision check. They change none of the earlier claims or verdicts.

- **A rate at one pressure (W).** "At this T, this pressure and in this gas, k(T, P) > F k_lim(T)." This is the evidence. The claim that it refutes is the opposite,
  k(T, P) <= F k_lim(T) at every T of the range and at the listed pressures, as [claims.md](claims.md#a-falloff-rate-at-one-pressure-above-the-collision-limit) has it. The gas is one pure species, N2 unless
  `--bath` names another, with [M] = its efficiency times P/(RT). It is taken as an ideal gas; whether the
  thermo file calls it a solid is not looked at. The search tries the pressures of `--pressures` (1 and 100 atm) in rising order and
  keeps the first that works. The verdict is REFUTED, or UNKNOWN: the certificate supplies no witness. UNKNOWN does not say that the rate is
  below the limit, also where a reason is printed: the data can be of a form that we do not evaluate. **100 atm is the value of the ideal-gas law.** All directions of falloff lines are tried, not only those whose kinf is above the limit.
- **The total at every pressure (U).** "The total of all channels of A + B is <= F k_lim at every T in the range, at every pressure and in
  every mixture." This is Proposition 3, with the seven points of [the list](#what-a-checker-must-test-before-it-uses-a-bound). The verdict is VERIFIED or UNKNOWN: a sum of
  bounds above F k_lim refutes nothing, and a certificate may also give no bound at all, which is UNKNOWN too. It is a class of its own, "total at every pressure", next to the four older ones. A pair with a
  channel for which no such bound is certified here gets no such sum and is listed with the reason (a printed REV rate is one, although it has a value at every pressure). A pair without falloff lines is not in this class either: its main sum already says it.

"Above k_lim" is not "wrong": k_lim is [a model](collision-limit.md#what-the-limit-is), and the sigma and epsilon in it are the mechanism's own. Several rows have the same printed
numbers in more than one mechanism, so the rows are not independent findings.

**500-2000 K**, counts at F = 1/2/10/100

| Mechanism | above F k_lim at 1 or 100 atm | total VERIFIED at every pressure | pairs without a bound |
|---|---|---|---|
| LLNL hydrogen (Ó Conaire et al.) | 0 of 2 | 2/2/2/2 of 2 | 4 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 0 of 3 | 3/3/3/3 of 3 | 5 |
| Galway syngas/NOx 2017 (Zhang et al.) | 0 of 12 | 11/11/11/11 of 11 | 12 |
| San Diego mechanism | 1/1/0/0 of 23 | 21/21/22/22 of 22 | 11 |
| FFCM-1 | 0 of 29 | 25/26/26/26 of 26 | 6 |
| GRI-Mech 3.0 | 0 of 29 | 27/28/28/28 of 28 | 12 |
| LLNL ethanol (Marinov) | 2/2/0/0 of 30 | 25/25/27/27 of 27 | 14 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 1/1/0/0 of 14 | 4/4/4/4 of 5 | 24 |
| JetSurF 2.0 | 4/4/1/0 of 262 | 230/230/231/233 of 234 | 11 |
| LLNL n-heptane 3.1 | 4/4/3/1 of 34 | 27/28/29/31 of 33 | 10 |
| AramcoMech 3.0 | 3/2/1/0 of 54 | 44/46/47/47 of 48 | 8 |
| LLNL iso-octane 3 | 4/4/3/1 of 32 | 25/26/27/29 of 31 | 10 |
| CRECK C1-C16 high temperature | 2/0/0/0 of 38 | 33/36/36/36 of 36 | 10 |
| together | 21/18/8/2 of 562 | 477/486/493/499 of 506 | 137 |

**300-2500 K**, counts at F = 1/2/10/100

| Mechanism | above F k_lim at 1 or 100 atm | total VERIFIED at every pressure | pairs without a bound |
|---|---|---|---|
| LLNL hydrogen (Ó Conaire et al.) | 0 of 2 | 2/2/2/2 of 2 | 4 |
| Galway hydrogen/syngas 2013 (Kéromnès et al.) | 0 of 3 | 3/3/3/3 of 3 | 5 |
| Galway syngas/NOx 2017 (Zhang et al.) | 0 of 12 | 11/11/11/11 of 11 | 12 |
| San Diego mechanism | 3/3/2/1 of 23 | 19/19/20/21 of 22 | 11 |
| FFCM-1 | 0 of 29 | 25/26/26/26 of 26 | 6 |
| GRI-Mech 3.0 | 0 of 29 | 27/28/28/28 of 28 | 12 |
| LLNL ethanol (Marinov) | 3/3/2/2 of 30 | 24/24/25/25 of 27 | 14 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 1/1/0/0 of 14 | 4/4/4/4 of 5 | 24 |
| JetSurF 2.0 | 5/4/3/3 of 262 | 229/229/230/231 of 234 | 27 |
| LLNL n-heptane 3.1 | 4/4/4/4 of 34 | 27/28/28/28 of 33 | 10 |
| AramcoMech 3.0 | 3/3/1/1 of 54 | 42/43/45/45 of 47 | 116 |
| LLNL iso-octane 3 | 4/4/4/4 of 32 | 25/26/26/26 of 31 | 10 |
| CRECK C1-C16 high temperature | 4/2/1/0 of 38 | 31/33/34/35 of 36 | 10 |
| together | 27/24/17/15 of 562 | 469/476/482/485 of 505 | 261 |

The pairs without a bound rise from 8 to 116 for AramcoMech and from 11 to 27 for JetSurF, because the thermo data of a species in 108 and in 16 more pairs do
not cover 300-2500 K. For the other mechanisms the number is the same on both ranges.

**500-2000 K**, F = 1, gas N2

| Mechanism | line | direction | P / atm | T / K | k/k_lim at least |
|---|---|---|---|---|---|
| San Diego mechanism | 358r | `2 C2H5(+M)=>C4H10(+M)` | 1 | 500 | 9.14 |
| LLNL ethanol (Marinov) | 211r | `c2h5+oh(+M)=>c2h5oh(+M)` | 1 | 589.35 | 2.94 |
| LLNL ethanol (Marinov) | 355r | `ch2+co(+M)=>ch2co(+M)` | 1 | 500 | 2.65 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 611r | `CH3+H(+M)=>CH4(+M)` | 100 | 649.2 | 3.41 |
| JetSurF 2.0 | 4152r | `C2H5+CH2-3-1C6H10(+M)=>C3H7-3-TAX1C6H10(+M)` | 1 | 2000 | 1.39 |
| JetSurF 2.0 | 4172r | `C6H10-12+nC3H7(+M)=>C2H5-4-SAX1C7H12(+M)` | 1 | 500 | 5.86 |
| JetSurF 2.0 | 4507r | `C2H5+C6H10-12(+M)=>C2H5-2-SAX1C6H10(+M)` | 1 | 500 | 49.9 |
| JetSurF 2.0 | 4522r | `C5H8-14+nC3H7(+M)=>S4XC8H15(+M)` | 1 | 500 | 3.37 |
| LLNL n-heptane 3.1 | 765f | `C2H+H(+M)=>C2H2(+M)` | 1 | 500 | 1.96 |
| LLNL n-heptane 3.1 | 1585r | `2 C2H5(+M)=>C4H10(+M)` | 1 | 500 | 27.5 |
| LLNL n-heptane 3.1 | 1589r | `CH3+NC3H7(+M)=>C4H10(+M)` | 1 | 500 | 5.60e3 |
| LLNL n-heptane 3.1 | 2277r | `CH3+IC3H7(+M)=>IC4H10(+M)` | 1 | 500 | 2.84 |
| AramcoMech 3.0 | 1397f | `C2H+H(+M)=>C2H2(+M)` | 1 | 500 | 1.96 |
| AramcoMech 3.0 | 3364r | `C2H5+CH2OH(+M)=>NC3H7OH(+M)` | 1 | 500 | 1.009 |
| AramcoMech 3.0 | 3563r | `CH3+NC3H7(+M)=>C4H10(+M)` | 1 | 500 | 4.36 |
| LLNL iso-octane 3 | 807f | `C2H+H(+M)=>C2H2(+M)` | 1 | 500 | 1.96 |
| LLNL iso-octane 3 | 1627r | `2 C2H5(+M)=>C4H10(+M)` | 1 | 500 | 27.5 |
| LLNL iso-octane 3 | 1631r | `CH3+NC3H7(+M)=>C4H10(+M)` | 1 | 500 | 5.60e3 |
| LLNL iso-octane 3 | 2319r | `CH3+IC3H7(+M)=>IC4H10(+M)` | 1 | 500 | 2.84 |
| CRECK C1-C16 high temperature | 2197r | `CH3+NC3H7(+M)=>NC4H10(+M)` | 1 | 545.08 | 1.68 |
| CRECK C1-C16 high temperature | 24620r | `H+RXYLENE(+M)=>XYLENE(+M)` | 1 | 500 | 1.38 |

**300-2500 K**, F = 1, gas N2

| Mechanism | line | direction | P / atm | T / K | k/k_lim at least |
|---|---|---|---|---|---|
| San Diego mechanism | 242r | `CH2OH+CH3(+M)=>C2H5OH(+M)` | 1 | 300 | 19.6 |
| San Diego mechanism | 325r | `C2H5+CH3(+M)=>C3H8(+M)` | 1 | 300 | 9.56 |
| San Diego mechanism | 358r | `2 C2H5(+M)=>C4H10(+M)` | 1 | 300 | 1.01e4 |
| LLNL ethanol (Marinov) | 97r | `ch2(s)+h2o(+M)=>ch3oh(+M)` | 1 | 300 | 148 |
| LLNL ethanol (Marinov) | 211r | `c2h5+oh(+M)=>c2h5oh(+M)` | 1 | 589.38 | 2.94 |
| LLNL ethanol (Marinov) | 355r | `ch2+co(+M)=>ch2co(+M)` | 1 | 300 | 623 |
| DLR C1-C4 with chemiluminescence (Kathrotia et al.) | 611r | `CH3+H(+M)=>CH4(+M)` | 100 | 649.23 | 3.41 |
| JetSurF 2.0 | 4152r | `C2H5+CH2-3-1C6H10(+M)=>C3H7-3-TAX1C6H10(+M)` | 1 | 2500 | 3.05 |
| JetSurF 2.0 | 4172r | `C6H10-12+nC3H7(+M)=>C2H5-4-SAX1C7H12(+M)` | 1 | 300 | 2.57e4 |
| JetSurF 2.0 | 4507r | `C2H5+C6H10-12(+M)=>C2H5-2-SAX1C6H10(+M)` | 1 | 300 | 4.71e5 |
| JetSurF 2.0 | 4522r | `C5H8-14+nC3H7(+M)=>S4XC8H15(+M)` | 1 | 300 | 1.66e3 |
| JetSurF 2.0 | 4799r | `C2H5+CH3-2-C4H5-13(+M)=>CH3-3-TAXC6H10(+M)` | 1 | 300 | 1.03 |
| LLNL n-heptane 3.1 | 765f | `C2H+H(+M)=>C2H2(+M)` | 1 | 300 | 10.7 |
| LLNL n-heptane 3.1 | 1585r | `2 C2H5(+M)=>C4H10(+M)` | 1 | 300 | 6.57e4 |
| LLNL n-heptane 3.1 | 1589r | `CH3+NC3H7(+M)=>C4H10(+M)` | 1 | 300 | 1.32e9 |
| LLNL n-heptane 3.1 | 2277r | `CH3+IC3H7(+M)=>IC4H10(+M)` | 1 | 300 | 514 |
| AramcoMech 3.0 | 1397f | `C2H+H(+M)=>C2H2(+M)` | 1 | 300 | 10.7 |
| AramcoMech 3.0 | 3364r | `C2H5+CH2OH(+M)=>NC3H7OH(+M)` | 1 | 300 | 2.43 |
| AramcoMech 3.0 | 3563r | `CH3+NC3H7(+M)=>C4H10(+M)` | 1 | 495.65 | 4.36 |
| LLNL iso-octane 3 | 807f | `C2H+H(+M)=>C2H2(+M)` | 1 | 300 | 10.7 |
| LLNL iso-octane 3 | 1627r | `2 C2H5(+M)=>C4H10(+M)` | 1 | 300 | 6.57e4 |
| LLNL iso-octane 3 | 1631r | `CH3+NC3H7(+M)=>C4H10(+M)` | 1 | 300 | 1.32e9 |
| LLNL iso-octane 3 | 2319r | `CH3+IC3H7(+M)=>IC4H10(+M)` | 1 | 300 | 514 |
| CRECK C1-C16 high temperature | 1022r | `CH2+CO(+M)=>CH2CO(+M)` | 1 | 300 | 57.1 |
| CRECK C1-C16 high temperature | 2197r | `CH3+NC3H7(+M)=>NC4H10(+M)` | 1 | 545.1 | 1.68 |
| CRECK C1-C16 high temperature | 19361r | `BENZYNE+H(+M)=>C6H5(+M)` | 1 | 300 | 8.89 |
| CRECK C1-C16 high temperature | 24620r | `H+RXYLENE(+M)=>XYLENE(+M)` | 1 | 436.864 | 1.41 |

JetSurF 4799r on 300-2500 K is the one row of these two tables whose printed kinf is VERIFIED at F = 1, so not above the limit (k/k_lim at most 0.997).
The rate at 1 atm is above kinf because its TROE numbers give Fcent > 1, about 5.5 at 300 K.

The last column of the last two tables is rounded down. T is the point of the proof, not a claim about where the ratio is largest. Where a row says
1 atm, we did not look for a larger ratio at 100 atm.

**Against the floats of section 3.** We compared every direction and every pair, at all four factors, with the float program (`compare_falloff.py`, results in
`experiments/survey1/results/compare_falloff.json`). The verdicts differ for one pair only: H + o-C6H4 in JetSurF. Its line 1961r has commas between the TROE numbers.
The float program reads them, the checkers' reader refuses them, so the pair has no bound here. This is why section 3 has 507 and 506
pairs with 478 and 470 below k_lim, and this section 506 and 505 with 477 and 469. The proven ratios of the witnesses lie within
1e-5 (relative) of the float maximum on the grid. The proven bounds of the totals are 1% to 50% above the float ones: the search leaves that slack on purpose.

**What has been read.** Section 1 was read four times by a language model. The list of what a checker must test and this implementation were read three times more by one, which found
[faults](#what-was-not-tested) each time. The repairs after the last reading were reviewed only by us. What the implementation was tested with: rates from Cantera 3.2.0, values
worked out by hand, and forged certificates, in `tests/test_collision_falloff.py`.

## Correction, 30 December 2026: the TROE numbers of eight DLR lines

This note and [survey.md](survey.md) said that eight tested lines of the DLR mechanism print `TROE/0.5 0 0 0/`. The file prints this on four of them:

| Line | first TROE number | the other three |
|---|---|---|
| 433 | 0.5 | 0 |
| 451, 574, 728 | 0.500 | 0 |
| 492 | 0.60 | 0 |
| 570 | 0.36 | 0 |
| 586 | 0.45 | 0 |
| 686 | 0.350 | 0 |

**What changes: only the text.** T*** = T* = 0 on all eight, so Fcent is not defined as printed, whatever the first number is. The checkers read the numbers from the
file and refuse such a line because of the two zeros, before they use the first number. In the float program, Cantera's reading makes every term 0, again whatever the first
number is. A constant Fcent = 0.5 was used only in the side run above, for 433f and 728r, and both print 0.5. So no verdict and no number used 0.5 for a line that prints something else.

**How it got in.** The sentence with one form for all eight lines appears in the history on 29 December 2026 (commit ceb100e), already in this form, and later texts repeated it.
The list of lines came from a program that stores the line numbers and not their TROE numbers. Line 433 is the first of the list and prints `0.5`. That fits one line quoted
for all eight, but the history does not record how the sentence was made. The right values for 586 and 686 had been in [survey-sources.md](survey-sources.md) since
28 December; nobody compared the two notes.

## What was not tested

- The floats of section 3 are not certified; the results of [Now certified](#now-certified) are. Section 1 was read twice, each time by a language model that was given only that
  section (gpt-6.3-astra, effort high, 29 December 2026). After the first reading missing conditions were added and some side statements
  corrected. The second reading was of the repaired text and confirmed the three propositions. After it we made the list of what a checker must
  test more exact, and four side statements (two rows of the table, REV, and REFUTED for kinf). This last change was part of the next reading.
- The two checkers with their falloff code, and section 1, were read in a clean room on 30 December 2026 (gpt-6.3-astra, effort high). The bounds, the units and the
  three propositions held. It found these ways to a false verdict, all repaired since:
  a range that starts exactly at a Tmid was not tested with the data that count there; a product with the coefficient 0 made a channel that changes nothing count as one that
  consumes the pair; the temperature of a witness was printed rounded; `refuted_extends` could be true although a left-out rate is negative or not defined; text of a
  certificate could print a line that looks like a verdict; a line with rate 0 and no LOW, or with kinf = 0, vanished from the reasons; a temperature of 1e309 ended in a
  crash; a certificate with repeated keys was accepted. It also corrected wording here and in the claims.
- The first repair and section 1 were read once more in the same way, on the same day, by the same model. The cases above were closed and section 1 held, up to side
  statements that we have qualified since. It found more, all repaired since:
  a reverse rate with A = 0 was left out as zero although its Kc does not exist, so an undefined total was VERIFIED; `refuted_extends` was true over a reverse rate of a
  species that is not a gas, of a line that does not balance, or with FORD or RORD orders; a rate without thermo data was said to vanish for P -> 0; a lower bound was accepted at a
  PLOG pressure where one PLOG line has no positive sum; the assumptions did not say that a zero printed with an exponent is exact within the digits; an UNKNOWN item could count
  as refuted within the digits; two gas names could print alike; a valid certificate with a very long node was rejected, and a huge coefficient could exhaust the memory;
  NaN was accepted in unused fields.
  Since then `refuted_extends` is decided at the temperature of the refutation; the first repair had asked for the left-out rates on the whole range, which is more than a REFUTED needs.
- The repaired checkers were read a third time in the same way, on the same day, by the same model, which could now run them. It found no false verdict for a species with one
  transport entry and a positive mass, and Propositions 1 and 3 sufficed for the bounds. It found six points, listed in
  [claims.md](claims.md#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026) and repaired since.
  **The repairs after this reading were reviewed only by us**, and nothing here has been read by a person outside the team.
- The maxima come from a grid of 1 K. A sharp peak between grid points could change a value close to 1; we did not refine the grid.
- (W) for sums, and mixtures other than all efficiencies 1 and pure N2. A bath gas with a large efficiency (H2O, for example) would lower the pressures.
- Whether a T and P at which k passes k_lim matters in an application, and the effect on any simulation.
- Programs other than Cantera, and how they read `TROE/x 0 0 0/`.
- k_lim itself: sigma and epsilon are the mechanism's own, as everywhere in the survey.

## Commands

    python3 -I tools/fetch.py                                              # the files, into cache/
    uv run --locked python experiments/survey1/falloff.py                  # section 3; writes results/falloff.json
    uv run --locked python experiments/survey1/compare_cantera_falloff.py  # writes results/cantera_falloff.json
    uv run --locked pytest -q tests/test_falloff.py

The certified claims, for one mechanism; `--total` and `collision_total_check` give the total at every pressure:

    mkdir -p out
    uv run --locked python -m chemcert collision cache/grimech30.dat cache/thermo30.dat cache/transport.dat \
        --range 500 2000 --factor 1 2 10 100 --bath N2 --pressures 1 100 --out out/gri.json
    uv run --locked python -m chemcert.collision_check out/gri.json cache/grimech30.dat cache/thermo30.dat cache/transport.dat

For all 13 mechanisms:

    uv run --locked python experiments/survey1/survey.py search KEY        # certificates, into out/survey1/
    uv run --locked python experiments/survey1/survey.py check KEY         # the separate checkers; writes results/KEY.json
    uv run --locked python experiments/survey1/compare_falloff.py          # against section 3; writes results/compare_falloff.json
    uv run --locked pytest -q tests/test_collision_falloff.py

## Sources

[1] R. J. Kee, F. M. Rupley, J. A. Miller, *Chemkin-II: A Fortran Chemical Kinetics Package for the Analysis of Gas-Phase Chemical
Kinetics*, Sandia report SAND89-8009 (September 1989), <https://www.osti.gov/servlets/purl/5681118>, doi 10.2172/5681118. Read on 2026-12-29.
[2] CHEMKIN Collection, Release 3.6 (2000), manual, <https://academicweb.nd.edu/~powers/ame.60636/chemkin2000.pdf>. Read on 2026-12-29.
[3] Cantera 3.2.0, `src/kinetics/Falloff.cpp`, `include/cantera/kinetics/Falloff.h` and `interfaces/cython/cantera/ck2yaml.py`. Read on 2026-12-29.
