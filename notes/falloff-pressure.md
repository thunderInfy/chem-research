# Falloff lines at finite pressure: what could be said, and is it worth it?

*A scoping note, 29 December 2026. No checker was changed for it. Proven = on paper, below, and read by nobody else yet. Float = a
number from a program on a grid, not certified.*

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

### One line, forward

**Proposition 1 (proven).** Let T be fixed, kinf > 0 and k0 >= 0 (so A > 0 in both printed constants, or A = 0 in LOW), and let no efficiency be
negative. Then for every [M] >= 0

    LOW alone                       k <= kinf
    TROE, Fcent > 0                 k <= kinf max(1, Fcent)
    SRI, B >= 0 and d >= 0          k <= kinf d T^e max(1, B)

*Proof.* Pr >= 0, so 0 <= Pr/(1 + Pr) < 1. At Pr = 0 k = 0. For Pr > 0:
TROE: y is a real number, so 1/(1 + y^2) is in (0, 1] and log10 F lies between 0 and L. Where N = 0.14 x, y has a pole; there |y| -> infinity from both
sides, so F -> 1, and the bound holds for the continuous extension and for any program that gets 1 there. If N = 0.14 x holds
at x = 0, then N = 0, Fcent = 10^(0.75/1.27) = 3.9, and y = -1/0.14 for every other x: F is a constant between 1 and Fcent.
SRI: X is in (0, 1], so B^X lies between 1 and B. (For B = 0, B^X = 0.) QED.

The bound does not contain [M]. So it holds for every pressure, every mixture and every set of efficiencies >= 0 at once. Our reader refuses a
negative efficiency. With all efficiencies 0, k = 0 and the bound is true but useless.

**When a condition fails:**

| Case | What happens |
|---|---|
| A of kinf and of k0 have opposite signs | Pr < 0: the logarithm is not defined, and the formula has no meaning. No bound |
| both A negative | Pr >= 0 and k <= 0. The bound 0 holds, but only as part of a DUPLICATE sum does such a line make sense |
| A = 0 in kinf | Pr is a division by zero. Not tested today either |
| Fcent <= 0 (possible for a outside [0, 1]) | not defined as printed. In Cantera's reading Fcent = 1e-300, so k <= kinf |
| T*** = 0 or T* = 0 | not defined as printed. In Cantera's reading that term is 0. With both 0 and no third term the bound is kinf in every reading in which the two terms add up to at most 1 |
| T** = 0 | as printed the term is exp(0) = 1, so Fcent >= 1 and up to 2 for a in [0, 1]; in Cantera's reading it is absent. The two readings give different bounds. The larger covers both |
| SRI with B < 0 | B^X is not real. No bound |
| SRI with d < 0 | k <= 0 |

### How sharp?

**Proposition 2 (proven).** Let k0 > 0, and let [M] take every value > 0.

- LOW alone: the supremum over [M] is kinf, not reached.
- TROE with Fcent <= 1: at log10 Pr = N/0.14 - C = 5.757 - 8.401 L (at least 5.757) F = 1, so k = kinf/(1 + 1/Pr) >= (1 - 1.8e-6) kinf. The bound kinf is
  sharp to two parts in a million, although k goes to the smaller kinf Fcent^0.0192 for [M] -> infinity.
- TROE with Fcent > 1: F = Fcent only at x = 0, where Pr = 10^-C = 2.51 Fcent^0.67. There k = kinf Fcent Pr/(1 + Pr), so the bound is too large by a factor of
  at most 1 + 0.398 Fcent^-0.67 < 1.40.
- SRI with B <= 1: F -> d T^e for Pr -> infinity, so the bound is the supremum.
- SRI with B > 1: F is largest at Pr = 1, where Pr/(1 + Pr) = 1/2. The bound is too large by a factor of at most 2.

So for Fcent <= 1, (U) at F is the statement we already prove for kinf, up to 2e-6. **And a kinf above F k_lim by more than 2e-6 always
means that some [M] exists with k > F k_lim** (LOW, TROE with Fcent <= 1). REFUTED for kinf is therefore about the formula too; what is open is
only whether that [M] is one that occurs. At the TROE maximum Pr is above 5e5, which can be an absurd pressure.

**(U) can be true and stay undecided:** for Fcent > 1 or B > 1, inside the factors 1.40 and 2 above. The supremum of a function of one variable
Pr could be bounded piece by piece, which would close the gap at the price of a second variable. DUPLICATE lines add another gap, next.

### Several lines, the reverse direction

*DUPLICATE lines, or lines with the same reactants and products:* k is a sum, so the sum of the bounds bounds it. It is not sharp:
the maxima are at different Pr, and lines with different efficiencies see different [M]. If a duplicate has two negative A, its bound is 0.

*Reverse from thermo:* k_r = k_f/Kc, and Kc depends on T only. So all bounds and all statements on sharpness hold with kinf/Kc in place of kinf. Pr is always formed with the
printed forward kinf and k0.

*REV on a falloff line:* the CHEMKIN manuals do not allow it. "LT or REV given for a fall-off reaction" is in the list of errors
of the Interpreter ([1], p. 44; the same in [2], section 4.4.4.5). Cantera's converter accepts it and makes the reverse a separate
reaction with the REV rate alone, without the falloff factor. In that reading k_r has no pressure and today's test is already (U). A
program that multiplied by Pr/(1 + Pr) F would need the factor max(1, Fcent). No falloff line in the 13 files has a REV line ([our count](survey.md#correction-29-december-2026-falloff-lines)).

### All reactions of A + B

**Proposition 3 (proven).** Let the plain and PLOG channels of a pair be as in the sum we test today (with every printed PLOG rate
positive), and let k_j <= U_j(T) be the bounds above for its (+M) channels. If main(T, P) + sum U_j(T) <= F k_lim(T) at every
pressure printed in one of the PLOG lines, then the total is <= F k_lim at every pressure and in every mixture.

*Proof.* sum U_j does not depend on P. main is convex in ln P between neighbouring printed pressures and constant outside
([why](collision-limit.md#plog-rates-at-every-pressure)), and stays so with a constant added. So main + sum U_j is largest at a printed pressure, and it is at least the
total, whatever [M] each line sees. QED.

A plain channel may have a negative A; nothing in the proof needs its sign. The result is VERIFIED only: a sum of
bounds above F k_lim refutes nothing. What still keeps a pair from being complete:

- A + B + M without PLOG: k0 [M] grows without limit, so (U) is false for it. A bound would need a largest pressure in the claim.
- (+M) without LOW, HIGH, Chebyshev, and a falloff line for which a condition above fails.
- Directions with no testable rate: thermo data missing or ending inside the range, unbalanced lines, FORD.

### The draft we started from

It said F <= max(1, Fcent), so k <= kinf max(1, Fcent), and F <= d T^e max(1, b). Both are right under the conditions above. What it did not say:
the b is the bracket B and not the SRI number b; d >= 0 and B >= 0 are needed; for T** = 0 the bound depends on the reading; and for
Fcent <= 1 the bound is reached to 2e-6, so for most lines (U) can say nothing that kinf does not.

## 2. What we expect, written before the program ran

Known before: the certified verdicts on kinf (562 directions; REFUTED at F = 1: 29 on 500-2000 K, 35 on 300-2500 K), and that Finf is at most
1.058, so Fcent is at most about 19; Finf > 1 occurs on 123 lines of JetSurF, 3 of CRECK, 2 each of AramcoMech 3.0 and FFCM-1.

1. *(U), single directions.* At F = 1 at least 95 % of the kinf-VERIFIED directions pass the bound. Those that fail are the DLR lines with
   `TROE/0.5 0 0 0/` (8 lines, no defined Fcent) and at most 10 of JetSurF, because of Fcent > 1. Among them JetSurF 4799r on 300-2500 K.
2. *(W).* Of the kinf-REFUTED directions about a third exceed k_lim at 1 atm already, and about two thirds at 100 atm. Lines between large
   radicals pass first. Pure N2 changes little, because its efficiency is mostly 1.
3. *Sums.* About three quarters of the 519 sums with (+M) become complete for every pressure; the others keep an A + B + M. More than 90 % of the
   new complete sums are VERIFIED at F = 1.
4. *Recommendation.* Probably U for the sums, because it turns "in the limit [M] -> 0" into "at every pressure", and little from U for
   single directions.

## Sources

[1] R. J. Kee, F. M. Rupley, J. A. Miller, *Chemkin-II: A Fortran Chemical Kinetics Package for the Analysis of Gas-Phase Chemical
Kinetics*, Sandia report SAND89-8009 (September 1989), <https://www.osti.gov/servlets/purl/5681118>, doi 10.2172/5681118. Read on 2026-12-29.
[2] CHEMKIN Collection, Release 3.6 (2000), manual, <https://academicweb.nd.edu/~powers/ame.60636/chemkin2000.pdf>. Read on 2026-12-29.
[3] Cantera 3.2.0, `src/kinetics/Falloff.cpp`, `include/cantera/kinetics/Falloff.h` and `interfaces/cython/cantera/ck2yaml.py`. Read on 2026-12-29.
