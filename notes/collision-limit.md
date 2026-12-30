# Rate constants against the collision limit, over a whole temperature range

2026-12-28. Made with `chemcert.collision`; the commands are at the end.

For each reaction direction with two reactant molecules we ask: is k(T) <= F k_lim(T) at every T in [Ta, Tb]? The user
gives F, Ta and Tb. The answer is VERIFIED (proved on pieces that cover the range), REFUTED (proved false at one exact
temperature) or UNKNOWN. Each comes with a certificate that a separate small program checks. A later section asks the same
for all reactions of A + B together.

Screening a mechanism over a temperature range was the goal of Chen et al. (2017) and Yalamanchi et al. (2020) before us,
so finding rates above the limit is not a result in itself. What we add is the guarantee for the whole range and a
certificate that a separate program checks. We found no precedent for those two in what we read ([prior-art.md](prior-art.md)). For PLOG rates the answer holds [at every pressure](#plog-rates-at-every-pressure).

## What the limit is

k_lim is a model of the collision rate: two spheres with a Lennard-Jones potential and the sigma and epsilon of the mechanism's own transport
file. We use it as a yardstick. It is not an upper limit that holds for every reaction: attraction between dipoles or ions, or quantum effects
for light atoms such as H, can make a true rate larger. REFUTED says "exceeds F times this model rate at one T". It does not say that the
rate is impossible, or which number causes it. If a reverse rate kf/Kc is large, the cause can be kf or the thermo data. VERIFIED says "not above F times this model
rate", which includes equality. It does not say that the rate is right.

**Sums over channels.** A sum over several reactions of A + B can be compared with k_lim in this sense only if the reactions compete for the same collisions, so
that one collision counts for one of them at most. We don't check that. It can fail if a line is a lumped fit that already contains another line, or if
an association rate at high pressure stands beside products that form through the same intermediate.

## The limit

    k_lim(T) = N_A sigma^2 sqrt(8 pi kB T/mu) Omega(T*),   sigma = (sA + sB)/2,  eps = sqrt(eA eB),  T* = kB T/eps
    Omega(x) = 1.16145 x^-0.14874 + 0.52487 exp(-0.7732 x) + 2.16178 exp(-2.43787 x),   halved if A = B

sigma and eps/kB come from the mechanism's own transport file, also for polar molecules. Omega is the fit of Neufeld,
Janzen and Aziz (1972) for the collision integral (2,2)*, valid for 0.3 <= T* <= 100. No tested direction left that
range. We take the printed fit as the definition. We have not read the 1972 paper: the coefficients are from the source
of the Python package `chemicals`, which has one more sine term. That term is at most 0.12 % of Omega, and none of the
checkers we read uses it. Against the tables in Cantera our fit is within 0.6 %; the largest difference we saw is at
T* = 100.

What existing checkers do:

| Tool | Collision integral | A + A | Temperatures |
|---|---|---|---|
| [RMG-Py](https://github.com/ReactionMechanismGenerator/RMG-Py/blob/main/rmgpy/reaction.py), `calculate_coll_limit` | this (2,2)* fit | no 1/2 | the two ends |
| [ChemCheck](https://par.nsf.gov/servlets/purl/10259944), Eqs. 5-7 | labelled (1,1)*, but the printed coefficients are those of (2,2)* | no 1/2 | one, chosen by the user |
| [Killingsworth et al. (2020)](https://www.osti.gov/servlets/purl/1771432), Eqs. 6-10 | (2,2)* from tables, at a fixed 1000 K; sigma and eps not from the mechanism's file | **1/2** | a list |
| [Arrhenius.jl](https://github.com/DENG-MIT/Arrhenius.jl) | hard spheres | no 1/2 | every 300 K |
| [Chen et al. (2017)](https://doi.org/10.1016/j.combustflame.2017.08.005), Eqs. 1-4 | labelled (1,1)*, but the printed coefficients are those of (2,2)* | no 1/2 mentioned | the maximum over a range; how it is found is not said |
| [Yalamanchi et al. (2020)](https://doi.org/10.1002/kin.21373) and [their code](https://github.com/kiranyalamanchi/CLC_script) | labelled (1,1)*; the coefficients, only in the code, are those of (2,2)* | no 1/2 in the code, not mentioned in the paper | every 50 K, 300-2000 K |

RMG and ChemCheck print 2.437887 for our 2.43787, which changes Omega by about 2 parts in a million. We found no
statement in RMG or ChemCheck about identical reactants.

**(2,2)* or (1,1)*.** The checkers whose formula we could read use (2,2)* numbers, so we do. It is also the larger: for
the printed fits and 0.3 <= T* <= 100 the ratio (2,2)*/(1,1)* is 1.074 to 1.133. So whatever (2,2)* refutes, (1,1)*
refutes too. The option `--integral "(1,1)*"` lowers k_lim by 7 to 12 %.

**The factor 1/2.** The [CHEMKIN-II manual](https://www.osti.gov/biblio/5681118) (SAND89-8009, Eqs. 49-55) defines the
rate of progress as r = k [A]^2 for a reaction as written, without a 1/2. With n molecules per volume there are n^2/2
pairs, so k_lim needs the 1/2. Without it, "VERIFIED at F" would mean 2F for A + A. The certificate prints this
assumption.

**Two checks of the formula.** A test computes k_lim for one pair by hand from the constants in SI units
(9.103e14 cm3/(mol s) at 1000 K). Another gets it from Cantera's binary diffusion coefficient of CH4 in N2, which uses
the same sigma and eps, and agrees within 2 %. Chen et al. (2017), p. 209, use 2.9e15 cm3/(mol s), their rate for
H + n-dodecane at 2500 K, as the upper limit for models without transport data. With the transport data of JetSurF we get
2.46e15, or 2.22e15 with (1,1)*. The paper does not give the sigma and eps used, so we cannot explain the difference.

## Method

For one Arrhenius line with A > 0, ln k is a constant + n ln T - E/(RT). For a reverse rate from thermo, ln Kc adds a constant + q ln T + r/T + a
polynomial in T, with other coefficients on each side of Tmid. The logarithm of a sum has no such form. The search picks T for the largest ratio in floating
point, then a list of temperatures that splits the range, also at every Tmid. The checker reads the input files itself, and works in 256-bit ball arithmetic:

- *Lower bound.* It evaluates the ratio at the one T of the certificate.
- *Upper bound, one line with A > 0.* On each piece of the range it bounds ln(k/k_lim) with the mean value theorem: the value at the
  middle, plus half the length times a bound on the slope over the whole piece.
- *Upper bound, several lines or a negative A.* It bounds ln(|k_i|/k_lim) of each line i in the same way, takes the exponential, and adds the results
  with their signs. If that is not enough, it uses the mean value theorem for the signed sum itself.
- *Tmid.* The range is cut there, and Kc can jump. The thermo data of both sides must satisfy the bound.
- *PLOG.* The same is done at each printed pressure. Why this is enough for all pressures is [explained below](#plog-rates-at-every-pressure).

The two bounds on the largest ratio are about 1 % apart. No verdict in the runs below was UNKNOWN.

DUPLICATE lines are summed, also with a negative A. Lines of the same form with the same reactants and products are treated as one
sum: ordinary lines with ordinary lines, PLOG with PLOG. For falloff reactions the printed high-pressure rate constant kinf(T) is tested, as a class of its own; the next section
says what that means.

All numbers are exact as printed. For each REFUTED direction the certificate also has a lower bound, at its one T, that holds for all
rate, thermo and transport numbers that round to the printed digits: half a unit of the last printed digit on each side, where trailing zeros count as
digits. Atomic weights, Tmid and the pressures of PLOG lines stay exact, and so does a zero printed with an exponent. All REFUTED
verdicts below are shown to hold within the digits in this sense, except one: JetSurF, 300-2500 K, F = 1, reverse from thermo. There our lower bound is
not above the limit. That does not show that some set of numbers with these digits stays within it, since we take each number at its worst separately.

A transport file can have several entries for one species with equal values and different digits, as `5.68` and `5.680`. Nothing
in the file says which one counts, so each number then has the widest of the printed intervals. This bound holds whichever entry
is meant, and does not depend on their order. In the surveyed mechanisms two species that react have such entries: C5H4OH in JetSurF and C7H7
in CRECK. The entry with the exact name counts, or else that of the one name that fits ignoring case; if several fit, there are no data.

### Transport entries that differ: only REFUTED

*Added on 30 December 2026, for the claim about one direction.*

If a species has several transport entries with different values, nothing in the file says which one a program reads. A direction with
such a reactant is compared with k_lim at the **largest sigma and the largest eps** among all entries of each reactant, also if the two
numbers come from different entries. That k_lim is at least the k_lim of every entry and of every mix of them:

1. Omega(x) = a x^-b + sum c exp(-d x), and all of a, b, c, d are positive, in both fits that we offer. Each term falls as x grows, so
   Omega falls strictly for **every** x > 0, inside and outside the range of the fit. The formula that the checker evaluates has no other
   term: no sine, no dipole, no polarizability. A test fails if a coefficient is not positive or if the checker evaluates another formula.
2. eps = sqrt(eA eB) grows with eA and with eB, so x = T/eps falls and Omega(T/eps) grows.
3. sigma^2 = ((sA + sB)/2)^2 grows with sA and with sB, as both are positive. The masses, T and the 1/2 for A = B have no transport number in
   them.

So replacing each of the numbers by its largest value cannot lower k_lim. This covers a program that takes the first entry, the last one,
sigma from one and eps from another, or for A + A one entry for each molecule. A rate above F times this k_lim is above F times the limit for
all of them: **REFUTED does not depend on which entry a program reads.** Within the digits, each number has the largest upper end of the
intervals of all entries.

The reverse does not work. A rate not above this k_lim can be above that of an entry with smaller numbers. VERIFIED would need the smallest
sigma and the smallest eps. We do not do that; the answer is then UNKNOWN with the reason "transport entries differ". The checker accepts no upper
bound on k/k_lim for such a direction, and so no VERIFIED, whatever the certificate says. The ratio printed is a lower bound for every
entry. The report prints all entries (line, eps, sigma) and the two numbers taken.

- These directions still count under "not tested": they have no limit of their own.
- If one of the entries is not positive or cannot be read, the species has no data, as before. A line that cannot be read counts for a species
  if its first word is the name in any case. A name glued to the next number is not recognized; such a line is only listed as skipped.
- For a falloff line only the printed kinf(T) is compared, not the rate at a pressure.
- **The sum over all reactions of A + B is not covered.** A pair with such a species still gets no verdict there, with its reason.
- The other fields of an entry (geometry index, dipole moment, polarizability, rotational relaxation number) are not used in our k_lim, so
  it does not matter here whether they differ.

**What we expect**, written down before the certified run. This is our estimate in floating point on a 50 K grid, 500-2000 K, for single directions and
without PLOG rates. It is not a verdict.

| Mechanism | directions left out | above k_lim for every entry |
|---|---|---|
| JetSurF 2.0 | 86 | 0 |
| LLNL n-heptane 3.1 | 100 | 0 |
| LLNL iso-octane | 196 | 0 |
| AramcoMech 3.0 | 48 (7 PLOG) | 2: 5786f and 5791f, 1.23 at 500 K |
| CRECK C1-C16 | 2783 (112 PLOG) | 4: 2770r 22.4, 3147r 6.53, 27284r 4.69, 3149r 1.61, all at 500 K |

The PLOG numbers count sums of duplicate lines; as single lines they are 9 and 139.

**What came out.** Search and check ran on these five files with the code before and after the rule. For JetSurF, heptane, iso-octane and
AramcoMech the 500-2000 K numbers are those of the table. **For CRECK we expected 4 directions above k_lim (F = 1) on 500-2000 K and found 5.** The four expected ones are there, with
the ratios expected. The fifth is 1076r, C2H5 + OH => C2H5OH (the reverse of the printed line), a PLOG rate: 1.10 k_lim at 100 atm and 818.717 K. The estimate evaluated no PLOG
rates; it only counted them (the 112 in the table). So it could not have found this one, and it was no test of the PLOG directions. No earlier verdict, bound or witness changed, neither for
single directions nor for the sums over a pair. The ratio is a lower bound for every entry and every mix, at the T given.

| Mechanism | 500-2000 K | 300-2500 K |
|---|---|---|
| JetSurF 2.0 | none | 4978r (high-pressure limit) 5.50 |
| LLNL n-heptane 3.1 | none | none |
| LLNL iso-octane | none | none |
| AramcoMech 3.0 | 5786f and 5791f 1.22 | 5786f and 5791f 3.91; 6027r+6037r (PLOG, 0.1 atm) 2.09 |
| CRECK C1-C16 | 2770r **22.3**; 3147r 6.53; 27284r 4.69; 3149r 1.60; 1076r (PLOG, 100 atm, 818.717 K) 1.10 | 27284r **534557**; 2770r **10448**; 3147r **156**; 3149r **60.7**; 27250r **30.4**; 3125r **25.8**; 16572r **10.4**; 3127r 9.77; 3239r 5.95; 16576r 2.49; 3616r 2.42; 577r 1.82; 3257r 1.34; 16564r 1.17; 1076r as on the left |

All others are at the lower end of the range, 500 K or 300 K. **Bold** is above 10 k_lim. Another model recomputed these
seven at 300 K and at 500 K without our numbers; its smallest ratio over all choices of entries meets each of our bounds
([recompute](../experiments/survey1/recompute/README.md#compared-with-our-certificates)).
Numbers are rounded down. All of them stay above k_lim within the digits.

- On 300-2500 K, 13 of the 48 directions of AramcoMech are not compared at all: a thermo entry that they need ends at 2000 K.
- We recomputed each ratio of this table in floating point with a separate short program that has its own reading of the files. The smallest
  ratio over all choices of eps and sigma among the entries is the bound of the certificate, to 2e-7 relative. That program was
  written by the same author and is not in the repository.
- 5786f, 5791f and 6037r are in a published list of violations in AramcoMech 3.0 ([comparison](survey.md)), which we could not
  confirm before. The fourth of that kind, 4768r, stays UNKNOWN.
- UNKNOWN here can be close to the limit: 16572r of CRECK has 0.984 at 500 K with the largest numbers. We did not look for directions that are
  above the limit of some entries but not of all.
- The tables of [survey.md](survey.md) count these directions under "not tested" and do not list them. The result files of the survey have them, under
  "transport entries differ", and the [author table](author-table.md) has 2770r of CRECK, the one above 10 k_lim on 500-2000 K.

### Falloff lines: what is tested

*Added on 30 December 2026. This section is about the claim on the printed kinf(T), which is unchanged. The same certificates now
prove two statements about the rate itself: a T, a pressure and a gas at which k(T, P) is above F k_lim, and, for the sum over
all reactions of A + B, a bound that holds at every pressure and in every mixture. Both, with the results:
[falloff-pressure.md](falloff-pressure.md#now-certified).*

*Corrected on 29 December 2026: this note said that a violation "concerns only the limit P -> infinity". The number tested was
always the printed kinf(T). No verdict changes ([the correction](survey.md#correction-29-december-2026-falloff-lines)).*

For a falloff line (LOW alone, with TROE or with SRI) k is the **printed high-pressure rate constant kinf(T)**, the first three
numbers of the line; in reverse the printed REV rate if there is one, otherwise kinf/Kc. This is what the literature compares
with the collision limit, and what the authors of a mechanism wrote down as a rate constant.

It need not equal the limit of the rate formula at high pressure. The CHEMKIN formula is k = kinf Pr/(1 + Pr) F, with Pr = k0 [M]/kinf.
For Pr -> infinity it gives kinf Finf. This needs a T at which the factor F is defined, k0/kinf > 0, a gas of the mixture with an
efficiency > 0 and, for SRI, B = a exp(-b/T) + exp(-T/c) > 0:

| Line | Finf |
|---|---|
| LOW alone (Lindemann) | 1 |
| TROE | Fcent^(1/(1 + 1/0.14^2)) = Fcent^0.01922... |
| SRI | d T^e, which is 1 if d and e are not printed |

For TROE: log10 F = log10 Fcent/(1 + (x/(N - 0.14 x))^2) with x = log10 Pr + C, where C and N depend on T only. For x -> infinity the
fraction goes to -1/0.14. For SRI: F = d T^e (a exp(-b/T) + exp(-T/c))^X with X = 1/(1 + (log10 Pr)^2) -> 0. If all gases of the
mixture have efficiency 0, [M] = 0 and k = 0 at every pressure; for SRI with B = 0, k = 0 at every finite pressure.

So both verdicts are about the printed constant, not about the rate that the mechanism uses at any pressure:

- REFUTED: the printed constant is above F k_lim. The mechanism need not reach that rate.
- VERIFIED: the printed constant is not above F k_lim. With Finf > 1 the formula can still exceed it at high pressure.

We leave Finf out because it is a property of the fitted formula. How little it would change is in the correction linked above.
A chemically activated line (HIGH) prints the low-pressure constant first, and a Chebyshev line prints no such constant. Neither is
tested. PLOG lines have [their own section](#plog-rates-at-every-pressure).

## Results

Each cell gives the number REFUTED at F = 1 / 2 / 10 / 100. The rest are VERIFIED.

| Mechanism | T / K | forward | explicit reverse | reverse from thermo | high-pressure limit |
|---|---|---|---|---|---|
| GRI-Mech 3.0 | 500-2000 | 1/1/0/0 of 273 | - | 1/1/0/0 of 256 | 1/0/0/0 of 29 |
| | 300-2500 | 2/1/1/0 of 273 | - | 1/1/1/0 of 256 | 1/0/0/0 of 29 |
| LLNL hydrogen | both | 0 of 13 | 0 of 13 | - | 0 of 2 |
| LLNL n-heptane 3.1 | 500-2000 | 1/1/0/0 of 1864 | 20/14/2/0 of 1866 | 0 of 50 | 6/5/4/2 of 34 |
| | 300-2500 | 3/2/1/0 of 1864 | 25/21/16/11 of 1866 | 0 of 50 | 6/5/5/5 of 34 |
| JetSurF 2.0 | 500-2000 | 3/1/0/0 of 1545 | - | 13/9/7/5 of 1328 | 4/4/1/0 of 262 |
| | 300-2500 | 8/3/0/0 of 1545 | - | 13/11/10/8 of 1309 | 4/4/4/3 of 262 |

A direction here is a sum over duplicate lines. A run takes less than 20 s, and its check less than 10 s.

**Not tested**, in directions of single lines, two per line:

| Reason | GRI | H2 | n-heptane | JetSurF |
|---|---|---|---|---|
| one reactant molecule | 30 | 2 | 1112 | 911 |
| three or more | 16 | - | 343 | 82 |
| a third body takes part | 24 | 8 | 22 | 21 |
| irreversible | 16 | - | 176 | 76 |
| the transport file has several, different entries for a reactant | - | - | 100 | 86 |
| A = 0 | - | - | 77 | - |
| no thermo data | - | - | - | 3 |
| thermo data do not cover the range | - | - | - | 19, only for 300-2500 K |
| **total** | 86 | 10 | 1830 | 1179 or 1198 |

The transport files of n-heptane and JetSurF give different numbers for 6 and 2 of the species used (C5H11-1, C5H11-2,
C5H11-3, C4H6CHO1-43, C4H6CHO1-44, NC4H9COCH3; iC4H5, C4H6). We do not choose between them. Since 30 December 2026 such a direction
can still be [REFUTED for all entries](#transport-entries-that-differ-only-refuted). Where the thermo file repeats
a species we use the first entry. Four real entries of the JetSurF thermo file cannot be read in the CHEMKIN columns and
are left out: C(S), HCCOH, lC6H9, cC6H9. The output lists all of this.

### Ten largest ratios, 500-2000 K

Lower bounds of the largest k/k_lim, without the high-pressure limits, at the temperature in K. The LLNL hydrogen
mechanism has no ratio above 0.3 (0.481 on 300-2500 K).

| GRI-Mech 3.0 | LLNL n-heptane 3.1 | JetSurF 2.0 |
|---|---|---|
| 4.01 at 2000: OH+H2O2=>HO2+H2O, 159f+161f | 16.6 at 500: OCHO+OH=>HO2CHO, 247r | 1.06e12 at 500: HO2+SXC5H11=>NC5H12+O2, 2187r |
| 2.47 at 500: C2H+OH=>C2H2+O, 47r | 11.4 at 500: OH+SC4H9O=>SC4H9O2H, 2035r | 1.50e8 at 500: H2O2+SXC5H11, 2190r |
| 0.849 at 500: HCCO+O, 53f | 8.30 at 500: C7H15O-2+OH, 4871r | 7.41e6 at 500: OH+SXC5H11, 2196r |
| 0.707 at 500: CH+CH2O, 214f | 8.30 at 500: C7H15O-3+OH, 4873r | 3.96e5 at 500: H2+SXC5H11, 2193r |
| 0.687 at 500: CH2CHO+O, 419f | 8.30 at 500: C7H15O-4+OH, 4875r | 1860 at 500: CH4+SXC5H11, 2199r |
| 0.479 at 500: CH+H, 77f | 7.27 at 500: C6H13O-1+OH, 3835r | 53.3 at 500: H2O+SXC5H11, 2184r |
| 0.460 at 500: C2H5+O, 393f | 6.51 at 2000: H2O2+PC2H4COC2H3, 4194r | 18.5 at 1032: C5H5O(2,4)+H=>C5H5+OH, 2035r |
| 0.408 at 500: CN+O, 316f | 6.23 at 500: C7H15O-1+OH, 4869r | 3.27 at 500: CH3TXcC6H10+HO2, 4598r |
| 0.393 at 500: CH+HCCO, 215f | 6.08 at 500: CH3COCH2O+OH, 892r | 3.18 at 500: C5H5O(2,4)+O, 2030r |
| 0.387 at 500: NNH+O, 306f | 5.20 at 500: OCH2OCHO+OH, 1006r | 2.70 at 2000: OH+cC6H12, 4880f |

The number is the line in the mechanism file, f is forward and r reverse.

### The largest ones, one by one

We looked up the largest ones in the files. All are printed there. We found no error in our reader or units. We recomputed
JetSurF 2187r and GRI 159f+161f with separate code from numbers typed in from the files, and got the same ratios.

- **JetSurF, all six reverse rates that consume SXC5H11 (2-pentyl).** Line 2187 is `NC5H12+O2 = SXC5H11+HO2 8.00E+13 0.00
  47590.0`, an ordinary forward rate. The large part is the thermo card of SXC5H11 (`Thermdat.txt`, lines 635-638). Its a6
  is 1.884e4 K, against 3407 K for 3-pentyl (S2XC5H11) and 4716 K for 1-pentyl (PXC5H11). The cards put the enthalpy of
  2-pentyl at 298 K at 41.5 kcal/mol and that of 3-pentyl at 11.2. Our inference is that something is wrong with this card. The check itself
  does not show that, and we have no source for the right numbers.
- **GRI, OH+H2O2=>HO2+H2O.** Line 161 of the pair, `1.700E+18 .000 29410.00`, dominates at 2000 K.
- **GRI, C2H+OH=>C2H2+O.** Line 47, `4.600E+19 -1.410 28950.00` for O+C2H2, divided by Kc.
- **n-heptane, 247r.** `REV/ 3.856E+08 1.532 -6.372E+03`: the negative activation energy makes the rate large at low T.
  2035r (`-5.752E+03`) and 4871r, 4873r, 4875r (`-6.922E+03`) have the same form.
- **High-pressure limits.** The largest is n-heptane 1589r, CH3+NC3H7(+M)=>C4H10(+M): 5600 at 500 K, 1.3e9 at 300 K. The
  file has `4.280E+14 0.000 6.990E+04` for the decomposition, with its REV line commented out, so we divide by Kc. Next is
  765f, C2H+H(+M)=>C2H2(+M), 176 at 500 K. That line has A = 1.000E+17 and temperature exponent 0.000. GRI (line 119) and
  JetSurF (line 723) have the same A, LOW and TROE numbers with exponent -1.000, and are not above k_lim. It looks as if the
  exponent was lost; that is our inference.

## What sampling would miss

REFUTED directions that are not above F k_lim at any of the sample temperatures, for F = 1 / 2 / 10 / 100:

| | 500-2000 K: the two ends | 600, 900, ..., 1800 K | 300-2500 K: the two ends | 300, 600, ..., 2400 K |
|---|---|---|---|---|
| GRI-Mech 3.0 | 0 | 0/2/0/0 | 0 | 0 |
| LLNL hydrogen | 0 | 0 | 0 | 0 |
| LLNL n-heptane 3.1 | 0 | 7/4/3/0 | 0 | 0 |
| JetSurF 2.0 | 0/0/1/0 | 6/3/1/0 | 1/0/0/0 | 1/0/0/0 |

So in these four mechanisms testing the two ends misses almost nothing. The two exceptions are both in JetSurF: 2035r,
largest at 1032 K, and 2092r. The larger numbers for the 300 K grid on 500-2000 K arise because that grid leaves out 500
and 2000 K, where the ratios are largest. The gain of the whole range is therefore the guarantee, not a longer list of
violations.

## How the two choices change the verdicts

- **Factor 1/2.** Leaving it out changes no verdict in any run, although 14 (GRI), 4 (H2), 56 (n-heptane) and 29 (JetSurF)
  of the tested sums have identical reactants.
- **(1,1)* for (2,2)*.** A few VERIFIED verdicts become REFUTED: GRI 0 on 500-2000 K and 1 on 300-2500 K, H2 0 and 0,
  n-heptane 1 and 2, JetSurF 3 and 3. All had a ratio within 12 % of F. Example: GRI 53f, HCCO+O, at F = 1 on
  300-2500 K, 0.969 becomes 1.060.

## All reactions of A + B together

One collision of A with B can lead to one product channel at most, so for channels that compete for the same collisions their sum is the rate to hold against
[the yardstick k_lim](#what-the-limit-is). With `--total` we compare the sum of k over all reactions that consume A + B,
whatever the products, with F k_lim. The verdicts and the certificate are of the same kind; `chemcert.collision_total_check`
checks them. It reads the input files and works out the pairs, their channels, what is left out and the kind of each
pair itself.

**What is summed.** Every direction tested above with these reactants: forward, explicit reverse and reverse from thermo,
each line and direction once. A direction that gives back its own reactants would be left out and listed; there is none
in the four files below. PLOG channels are in the sum, which is then tested
[at every pressure](#plog-rates-at-every-pressure). High-pressure limits are not.

**What is left out decides what a verdict means**, so there are three kinds of pair:

| Kind | Left out | VERIFIED | REFUTED |
|---|---|---|---|
| complete | nothing | the total is within F k_lim at every pressure | the total exceeds it at the T of the certificate, at P if the certificate names a P, otherwise at every pressure |
| complete for P -> 0 | only A + B (+M) and A + B + M, whose rates vanish as P -> 0 at fixed T and composition | the same, but only in that limit | without a P: the same in that limit, and at every pressure if no left-out rate is negative. With a P: for the listed channels at P; for the total at P if no left-out rate is negative; in the limit only if the checker can see that P is the lowest printed pressure of these channels. It does not notice when the rates at a higher P happen to be equal to those at the lowest |
| incomplete | anything else | for the channels listed only | for these channels; for the total if no left-out rate is negative (at P, if there is one) |

P -> 0 always means at fixed T and composition. Then the effective [M] of each line is proportional to P (or 0), so it goes to 0,
and PLOG lines are at their lowest printed pressure. The converse is false: with efficiencies near zero the effective [M] can be
small at any P, where the PLOG lines have another value. The class says nothing about that case. (Until 30 December 2026 it was
named after [M] -> 0.)

The checker proves for each falloff line that k -> 0 as [M] -> 0 on the whole range. This holds for the Lindemann form, for
SRI, and for TROE if Fcent(T) > 0. It holds for every falloff line left out here whose numbers we can read. One we cannot
read: JetSurF 1961, `C6H5(+M)=o-C6H4+H(+M)`, has commas between its TROE numbers (`TROE/ 0.902, 696., 358., 3856. /` on
line 1963). We accept only blanks between numbers and do not guess, so the pair H + o-C6H4 is incomplete. The output
names the line and the number. Read as the four numbers 0.902, 696, 358 and 3856, the line would vanish, on both ranges.
All other LOW and TROE data in the four files can be read, and there is no SRI, HIGH or PLOG.

A REFUTED is about one temperature T, which the certificate names. "No left-out rate is negative" means that every left-out rate is
proved to be defined and not negative at this T, at every pressure; the checker decides it and the certificate states it. It says nothing
about the total at other temperatures. The kind of a pair, and every VERIFIED, are decided on the whole range. In these four files the
condition holds for every REFUTED sum. For one of them the T matters: JetSurF C5H5+OH on 300-2500 K (F = 1). There 2012r,
C5H5+OH=>C5H6+O, is left out, and the thermo data of C5H5 end at 2000 K, so 2012r is not defined on the whole range. The excess is at
300 K, where it is defined and positive, so this REFUTED is certified for the total at 300 K. Until 30 December 2026 the certificate
tested only the signs of the printed numbers; the history is in [claims.md](claims.md#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026).

**Why "incomplete" matters.** For JetSurF H + C5H5O(2,4) on 300-2500 K the only listed channel is 2052f. It is at most
0.108 k_lim, so the pair is VERIFIED at F = 1. But 2035r, C5H5O(2,4)+H=>C5H5+OH, is left out, because the thermo data of
C5H5 end at 2000 K. With both channels the total is 18.6 k_lim at 1032 K, and above k_lim from about 554 to 2275 K. These
numbers are from Cantera, on a grid of 1 K. Cantera evaluates the thermo data beyond their range, so what it gives
above 2000 K relies on extrapolated data, and so does the 2275 K. The maximum does not: on 500-2000 K the pair is
complete, and there we prove that the largest total is between 18.61 and 18.80 k_lim. (Cantera does not read the commas
of line 1963 either; we removed them in a scratch copy.)

| Mechanism | T / K | complete | complete for P -> 0 | incomplete | REFUTED only in total |
|---|---|---|---|---|---|
| GRI-Mech 3.0 | 500-2000 | 2/2/0/0 of 297 | 0 of 36 | - | 0 |
| | 300-2500 | 3/2/2/0 of 297 | 0 of 36 | - | 0 |
| LLNL hydrogen | both | 0 of 19 | 0 of 3 | - | 0 |
| LLNL n-heptane 3.1 | 500-2000 | 21/15/2/0 of 2602 | 0 of 28 | - | 0 |
| | 300-2500 | 29/23/17/11 of 2602 | 0 of 28 | - | 1/0/0/0 |
| JetSurF 2.0 | 500-2000 | 17/10/7/5 of 1607 | 0 of 149 | 0 of 2 | 1/0/0/0 |
| | 300-2500 | 26/14/10/8 of 1591 | 0 of 149 | 1/0/0/0 of 6 | 6/0/0/0 |

Each cell gives the number of pairs REFUTED at F = 1 / 2 / 10 / 100. The rest are VERIFIED; none is UNKNOWN. A sum with
one channel counts too: on 500-2000 K, 128 pairs of GRI, 8 of hydrogen, 665 of n-heptane and 618 of JetSurF have
several. Without a main sum are pairs whose every direction is left out (4, 3, 15 and 94), pairs without k_lim (0, 0, 77
and 38), and directions with three or more molecules that belong to no pair (8, 0, 8 and 75). The output lists them.

**Which pairs exceed k_lim only in total?** Seven, all complete, all at F = 1 only. None of the seven totals is
above 1.40 k_lim. None exceeds twice k_lim only in total. So the sum adds little to the list of violations in these
files.

| Pair | sum/k_lim, at least | every single direction is at most | channels, k/k_lim at that T |
|---|---|---|---|
| JetSurF O+tC4H9 | 1.383 at 300 K; 1.261 at 500 K | 0.699; 0.638 | 1769f and 1770f, 0.69 each |
| JetSurF O+NC12H26 | 1.374 at 2500 K | 0.242 | 3424f-3428f, 0.24 each; 3423f, 0.18 |
| JetSurF O+NC11H24 | 1.310 at 2500 K | 0.253 | 3003f-3006f, 0.25 each; 3002f, 0.18; 3007f, 0.12 |
| JetSurF O+NC10H22 | 1.226 at 2500 K | 0.262 | 2850f-2853f, 0.26 each; 2849f, 0.19 |
| JetSurF O+NC9H20 | 1.146 at 2500 K | 0.274 | 2704f-2706f, 0.27 each; 2703f, 0.20; 2707f, 0.13 |
| JetSurF O+NC8H18 | 1.059 at 2500 K | 0.287 | 2567f-2569f, 0.28 each; 2566f, 0.21 |
| n-heptane HCO+OH | 1.051 at 300 K | 0.537 | 235f, 0.53; 283r, 0.52; 269r, 7e-16 |

O+tC4H9 is the only one on 500-2000 K. In every case the excess is spread over several channels of similar size; none is
one channel just below k_lim with small additions. All seven are shown to hold within the printed digits. That bound is
conservative, since it takes all rate, thermo and transport numbers at their worst together. We recomputed O+tC4H9,
O+NC12H26 and HCO+OH with separate code from typed-in numbers and got the same ratios.

- **O+tC4H9.** Lines 1769 (iC4H8+OH) and 1770 (CH3COCH3+CH3) have the same rate, `1.80E+14 0.00 0.0`. For the other
  butyl radicals and for propyl the file has 9.60E+13 on one line. Perhaps 1.8e14 was meant as the total and entered
  for both products. That is a guess: we did not read the source of the rate.
- **O + n-alkane.** The channels remove H at different sites, so they are different reactions and none is listed twice.
  Every two equivalent CH2 groups add the same rate (`3.65E+01 3.75 825`), while k_lim grows slowly with the chain
  length.
- **HCO+OH.** 283r is HCO+OH=>HOCHO, printed without (+M). It may be a high-pressure value; see the caveat below.

**With high-pressure limits.** The output has a second sum that adds the printed kinf(T) of A + B (+M). It is a sum of printed
constants and [not the total rate at any pressure](#falloff-lines-what-is-tested). For a
chemically activated system, a two-product channel that goes through the same intermediate as the association vanishes as P -> infinity, because the
intermediate is stabilized first. Then this sum can count the same collisions twice. A direct channel need not vanish. A REFUTED there is true of the printed constants, but its cause is ambiguous. We base nothing on it. On
500-2000 K it is REFUTED for 1/0/0/0 of 28 pairs in GRI, 0 of 2 in hydrogen, 6/5/4/2 of 33 in n-heptane and 4/4/1/0 of
237 in JetSurF. Each of these also has a single direction REFUTED at that F, on 300-2500 K too.

The same ambiguity is in some main sums. An association A + B = AB printed without (+M) is a two-molecule reaction for
us, although it may be a high-pressure value. On 500-2000 K, 510 pairs in n-heptane, 204 in JetSurF, 1 in GRI and none in
hydrogen have one, including 15 of the 21 and 4 of the 17 REFUTED at F = 1.

**Sampling.** For the seven pairs, testing the two ends of the range misses none. The grid 300, 600, ..., 2400 K misses
O+NC8H18 and O+NC9H20 because it stops before 2500 K. On 500-2000 K the grid 600, 900, ..., 1800 K does find O+tC4H9: the
sum is still 1.2 k_lim at 600 K and falls below k_lim only near 1120 K (these two values in floating point).

**Prior art.** RMG and ChemCheck compare each reaction with the limit separately, by their code and paper. So do
Arrhenius.jl and, by their description, Killingsworth et al. and Chen et al. (2017). Yalamanchi et al. (2020), p. 602,
state the principle: elementary reactions with the same reactants are together bounded by the collision limit. They use it
as the reason to test a lumped reaction by itself. They describe no sum over the listed reactions of a pair, and their code
forms none. We found no precedent for carrying out the test of the sum, in what we read.

## PLOG rates at every pressure

A PLOG line prints a rate k_i(T) at pressures P_1 < ... < P_m. We ask whether k(T, P) <= F k_lim(T) at every T in the range
and at **every** pressure.

**The rule we assume**, stated in every certificate: between two printed pressures ln k is linear in ln P; below P_1 and
above P_m the end rate holds. Several rates at one pressure are added before the interpolation. The A, n and E on the
reaction line itself are not used. Pressures are in atm.

**The argument.**
- Between P_i and P_i+1, ln k lies between ln k_i and ln k_i+1. So if k_i(T) <= F k_lim(T) for every i and every T in the
  range, the same holds at every P: VERIFIED. If one k_i(T*) > F k_lim(T*), the line is REFUTED at the printed pressure P_i
  and at T*. The certificate names both.
- The reverse rate is kf/Kc, and Kc does not depend on P. So the same holds for it. The thermo cards must cover the range,
  as before.
- DUPLICATE lines may have different pressures. We merge them. Between two neighbours of the merged list each term is the
  exponential of a linear function of ln P, so it is convex in ln P. So is the sum, and its maximum is at an end. Hence the
  merged pressures suffice.
- At a merged pressure that one line does not print, its rate is an interpolated one. If both neighbours are single rates
  with A > 0 this is again of the form A T^n exp(-E/RT), and we use it. Otherwise we bound it by the weighted mean of the
  two neighbours, which is enough for VERIFIED and is never used for REFUTED. The verdict can then be UNKNOWN. It never was
  in our runs.
- If an A is not positive, the sum at that pressure could be zero or negative, and ln k would not exist. Without a proof
  that the sum is positive over the whole range we give no upper bound, so the verdict is UNKNOWN unless some T gives
  REFUTED. Sums proved to be zero or negative somewhere are reported by themselves. None of the files below has such an entry;
  hand-made tests cover the case.
- In the test of single directions, lines with PLOG are added only to other lines with PLOG. A plain or falloff duplicate of
  a PLOG line stays a direction of its own. The sums over a pair, below, add plain and PLOG lines.

**What programs do.** The CHEMKIN theory manual [1] and Cantera's documentation and source [3] give this rule. They differ
in details:
- *Near a printed pressure.* CHEMKIN [1] uses the printed rate directly when P is within 1 % of it. Cantera has no such
  step. For lines with the same pressures nothing changes. For duplicates with different pressures the sum can then exceed
  its largest value at the merged pressures. By how much depends on the rates: the step can take one of them at a P that is up to 1 % away,
  so a rate that is steep in P can change a lot, and there is no general bound. (Until 30 December 2026 we wrote "slightly" here.) Our proof is for the rule without this step. One tested sum over duplicates has different pressures
  (AramcoMech 3.0, 4300 and 4307). Of the sums over a pair, 18 in AramcoMech on 500-2000 K and 17 on
  300-2500 K do, and 12 in CRECK on both ranges.
- *Repeated pressures.* The theory manual [1] adds them. The input manual [2] says there should be only one entry per
  pressure. Cantera adds them, and so do we. None of the files has one.
- *Order and number.* CHEMKIN asks for ascending order [2] and at least two pressures [1]. Cantera sorts, and accepts one.
  We test neither case and give the reason.
- *Sign.* CHEMKIN [1] asks that a sum with negative A stays non-negative at all temperatures of the simulation. Cantera
  tests the sum at six temperatures.
- *M on both sides, as in C4H6+M=C2H3+C2H3+M.* We take M as a label: k is the rate of the table and is not multiplied by [M],
  so the reverse above is a reaction of two molecules. The certificate states this reading and names the lines. The next
  paragraph gives the sources.
- *M on one side, or (+M).* We test neither and give the reason.

**What M on a PLOG line means.** Six lines in the 13 files have it, all in AramcoMech 3.0 (5544, 5549, 5554, 5559, 5564, 5569).
- *No factor [M].* The manuals do not treat the case. The input manual [2] says of PLOG that its data "will override the
  Arrhenius coefficients provided on the reaction line", and the theory manual [1] gives ln k by interpolation without [M].
  The general rule points the other way: "When a third body is needed, the concentration of the effective third body must
  appear in the expression for the rate-of-progress variable" [4, 3.4]. What decides it for us is what the programs do. In
  Cantera's issue 1165 [5] a user reports a run of Chemkin 2021 R1 with this mechanism, with and without `+M` on the PLOG
  lines, and no difference in the output. We did not run Chemkin ourselves. Cantera 3.2.0 removes the M when it converts such
  a line (`ck2yaml.py`: "strip optional third-body collider"), and its `Reaction.cpp` refuses it as superfluous in its own format.
- *Our runs of Cantera 3.2.0.* We gave it a made-up PLOG line A+B=D with and without M. At 1000 K, at 1 and at 10 atm, both
  rate constants and both rates of progress were equal in all 13 digits we printed. The same line without PLOG got the factor [M].
- *Units of A.* The input manual says only that they depend on the reaction. Cantera uses those of the line without M:
  cm^3/mol/s for two molecules, 1/s for one. So do we.
- *Efficiencies.* "For PLOG input, third-body enhancements are not allowed" [4, 3.6.4]. Cantera drops them without a message.
  We do not test a PLOG line that has them, and give the reason. None of the files has one.

**Results.** Three of the 13 files of our [survey](survey.md) have PLOG lines. Number REFUTED at F = 1 / 2 / 10 / 100; the
rest are VERIFIED at every pressure.

| Mechanism | PLOG lines | 500-2000 K | 300-2500 K |
|---|---|---|---|
| Galway syngas/NOx 2017 | 3 | 0/0/0/0 of 4 | 0/0/0/0 of 4 |
| AramcoMech 3.0 | 504 | 7/5/0/0 of 504 | 13/13/8/4 of 482 |
| CRECK C1-C16 high temperature | 306 | 3/2/1/0 of 208 | 5/3/1/1 of 208 |

The separate checker accepted every certificate. The survey lists the findings above F = 10 by line, what was not tested and
why, and a comparison of our k with Cantera's. For four of these lines we looked for the temperatures the fits were made for and
did not establish them ([survey-sources.md](survey-sources.md#5-for-which-temperatures-were-four-plog-lines-fitted)).

**In the sums over a pair.** `--total` adds the PLOG channels of A + B to its other channels. A plain two-molecule rate does
not depend on P. It is a constant in ln P, so adding it to a convex function leaves it convex, also when its A is negative. So
if the PLOG rates are positive, the sum has its maximum over P at a merged pressure of all PLOG channels of the pair. We test
it there, with the same interpolated rates and the same treatment of A <= 0 as for duplicates. The certificate names the
pressure, and the checker rebuilds the channels and the pressures from the input files. Three points need care:

- *Limit P -> 0.* Where (+M) channels are left out, the total at P -> 0 has the PLOG channels at their lowest printed
  pressure. A sum VERIFIED at all merged pressures covers that limit. A sum REFUTED at a higher pressure says nothing about
  the limit; it holds for the total at that pressure if no left-out rate is negative. In our runs no pair of this kind is
  REFUTED at a pressure above its lowest.
- *Sums with the printed kinf.* The sum with kinf of A + B (+M) takes every PLOG channel at its highest printed pressure only. It
  mixes two things: kinf [need not equal the limit of the formula at high pressure](#falloff-lines-what-is-tested), and the PLOG rate
  is that of a finite pressure. So it is a sum of printed constants, not the total at some pressure.
- *"REFUTED only in total".* A single PLOG direction is tested at every pressure, so "no single direction is REFUTED at this
  F" is about all pressures, not only the one at which the sum is largest.

What stays left out is A + B (+M), and A + B + M without PLOG. At finite P they depend on the density and on the mixture, and we have no
convexity argument for them. For A + B (+M) an upper bound of k over all pressures takes its place in a sum of its own, "total at every
pressure". It can be VERIFIED, never REFUTED: [falloff-pressure.md](falloff-pressure.md#now-certified). For A + B + M no such bound is certified here.

Pairs REFUTED at F = 1 / 2 / 10 / 100, before (PLOG left out) and now. None is UNKNOWN. The last column counts pairs with
nothing but left-out channels, which get no sum.

| Mechanism | T / K | | complete | complete for P -> 0 | incomplete | with high-pressure limits | no sum |
|---|---|---|---|---|---|---|---|
| Galway NOx | 500-2000 | before | 4/3/1/0 of 235 | 0 of 17 | 0 of 3 | 0 of 12 | 7 |
| | | now | 4/3/1/0 of 239 | 0 of 17 | - | 0 of 12 | 6 |
| | 300-2500 | before | 7/4/2/2 of 235 | 0 of 17 | 0 of 3 | 0 of 12 | 7 |
| | | now | 7/4/2/2 of 239 | 0 of 17 | - | 0 of 12 | 6 |
| AramcoMech 3.0 | 500-2000 | before | 20/17/9/4 of 2587 | 0 of 31 | 1/1/1/1 of 112 | 4/2/1/1 of 48 | 101 |
| | | now | 26/22/10/5 of 2775 | 0 of 41 | - | 4/2/1/1 of 48 | 15 |
| | 300-2500 | before | 36/24/12/8 of 2502 | 1/0/0/0 of 31 | 4/3/2/2 of 126 | 5/4/2/2 of 48 | 172 |
| | | now | 46/32/17/10 of 2668 | 1/0/0/0 of 40 | 4/4/3/2 of 34 | 5/4/2/2 of 48 | 89 |
| CRECK | 500-2000 | before | 8/5/4/2 of 7153 | 0 of 23 | 2/0/0/0 of 79 | 3/0/0/0 of 36 | 62 |
| | | now | 13/7/5/2 of 7271 | 0 of 32 | - | 3/0/0/0 of 36 | 14 |
| | 300-2500 | before | 22/16/7/4 of 7153 | 0 of 23 | 2/1/1/0 of 79 | 5/3/2/1 of 36 | 62 |
| | | now | 29/20/9/5 of 7271 | 0 of 32 | - | 5/3/2/1 of 36 | 14 |

Most of the change is in how many sums are complete. Every pair whose kind or verdict changed has a PLOG channel. Of the
added REFUTED verdicts, all but one belong to pairs with a single PLOG direction that is REFUTED at the same F. The exception is
IC4H8O+OH in AramcoMech on 300-2500 K, at F = 1: at 2500 K and 0.013 atm the sum is at least 1.294 k_lim, and each direction
is at most 0.929 at any pressure. The channels are 4348r (PLOG, 0.92), 3985r (0.31), 3886f (0.06) and 4353r (PLOG, 1e-4).

Seven other sums of these three files are REFUTED only in total, but PLOG is not the cause: five have no PLOG channel, and in
the other two (CRECK C3H5-A+OH and C6H5O+O) it adds less than 1e-4 k_lim. The survey
[lists them all](survey.md#pairs-refuted-only-in-total).

On 500-2000 K no pair of these three files is incomplete any more. Until 2026-12-29 three pairs of AramcoMech were, because we took the M of the PLOG lines
C4H6+M<=>...+M (5544, 5549, 5559) for a third body and left their reverse out. With M as a label they are tested. All three
directions and the sums of all three pairs are VERIFIED at F = 1. Largest k/k_lim on 500-2000 K, at most:

| Pair | line | the direction | the sum before, without it | the sum now |
|---|---|---|---|---|
| C2H3+C2H3 | 5544r | 0.00185 | 0.0463 (incomplete) | 0.0465 (complete) |
| C2H2+C2H4 | 5549r | 1.21e-8 | 7.88e-9 (incomplete) | 1.99e-8 (complete) |
| C3H3+CH3 | 5559r | 0.00282 | 4.04e-5 (incomplete) | 0.00284 (complete for P -> 0) |

On 300-2500 K 34 pairs of AramcoMech are incomplete, these three among them, because thermo data end inside the range.
"Incomplete" matters there. For C4H6+OH on 300-2500 K the listed channels reach
0.17 k_lim. With the left-out ones, Cantera gives 4.0 at 399 K and 1 atm, with thermo data outside their range.

**Prior art.** ChemCheck tests the sign of PLOG sums at seven temperatures, and Cantera at six. Yalamanchi et al.
(2020) compare PLOG rates with the collision limit at each printed pressure, every 50 K from 300 to 2000 K. They report all
PLOG rates of AramcoMech 1.3 within the limit (p. 604). The lists in their Supporting Information have PLOG directions above
the limit: 11 for AramcoMech 2.0 and 13 for 3.0. So screening PLOG rates is not a result in itself
([prior-art.md](prior-art.md)). A proof for all pressures and a whole temperature range is what we found no precedent for,
in what we read.

[1] Ansys Chemkin Theory Manual, 3.6.3, General Pressure Dependence Using Logarithmic Interpolation,
<https://ansyshelp.ansys.com/public/Views/Secured/corp/v271/en/chemkin_th/i93561.html>. It names Miller and Lutz as the
source of the method.
[2] Ansys Chemkin Input Manual, Auxiliary Reaction Data, PLOG,
<https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/chemkin_in/i18070.html>.
[3] Cantera 3.2, <https://cantera.org/3.2/reference/kinetics/rate-constants.html>; source of 3.2.0:
`include/cantera/kinetics/PlogRate.h`, `src/kinetics/PlogRate.cpp`,
`interfaces/cython/cantera/ck2yaml.py`, `src/kinetics/Reaction.cpp`. [1] to [3] read on 2026-12-28, the last two files on
2026-12-29.
[4] Ansys Chemkin Theory Manual 2025 R2,
<https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/pdf/Ansys_Chemkin_Theory_Manual.pdf>, read on 2026-12-29.
[5] <https://github.com/Cantera/cantera/issues/1165>, comment of 25 April 2022, read on 2026-12-29.

## Limits

- Only these four mechanisms, and for PLOG the three named there; only at F = 1, 2, 10, 100.
- For PLOG, "every pressure" holds for the interpolation rule given above, and says nothing about how good that rule is.
- That M on both sides of a PLOG line is no factor rests on a reported run of Chemkin and on Cantera, not on a sentence of the
  manuals. Three tested directions depend on it, all VERIFIED on 500-2000 K.
- The sum over all reactions of A + B covers two-molecule rates only, plain and PLOG. Where A + B (+M), or
  A + B + M without PLOG, is left out, a VERIFIED says nothing about the total at a finite pressure. A REFUTED holds for the total too
  if no left-out rate is negative, as in [the table above](#all-reactions-of-a--b-together). The class
  "total at every pressure" does for A + B (+M), as an upper bound only. A + M and A (+M) are not counted as reactions of A + B, although B can be the third
  body.
- Not supported, and listed in the output: Chebyshev, other rate forms, FORD/RORD orders, a non-integer
  coefficient or a charge on the reactant side of the direction tested (the capture rates of ions can be far larger; for a reverse rate the reactants are the products of the line), a reactant whose thermo card gives a mass that is not positive. None of these four mechanisms had a direction left out for one of these reasons.
- For falloff reactions the verdicts in this note are about the printed kinf(T): not the rate at a finite pressure, and not the value
  kinf Finf of the formula at infinite pressure ([what that means](#falloff-lines-what-is-tested)). At a finite pressure we
  can only refute, with one point in one pure gas; that a single falloff line is not above F k_lim at every pressure is not claimed.
- We did not test whether any of this changes a computed ignition delay or flame speed.

## Commands

    python3 -I tools/fetch.py
    mkdir -p out
    uv run --locked python -m chemcert collision cache/grimech30.dat cache/thermo30.dat cache/transport.dat \
        --range 500 2000 --factor 1 2 10 100 --out out/gri.json
    uv run --locked python -m chemcert.collision_check out/gri.json cache/grimech30.dat cache/thermo30.dat cache/transport.dat

| Mechanism | files in `cache/` | options |
|---|---|---|
| LLNL hydrogen | `h2_v1b_mech.txt h2_v1a_therm.txt h2_v1a_tran.txt` | |
| LLNL n-heptane 3.1 | `nc7_ver3.1_mech.txt n_heptane_v3.1_therm.dat.txt n_heptane_v3.1_transport.txt` | `--duplicates first --repair-columns` |
| JetSurF 2.0 | `Mech_JetSurF2.0.txt Thermdat.txt Trandat.txt` | `--duplicates first --skip-unreadable` |

For all reactions of A + B together, add `--total` and use the other checker:

    uv run --locked python -m chemcert collision cache/grimech30.dat cache/thermo30.dat cache/transport.dat \
        --range 500 2000 --factor 1 2 10 100 --total --out out/gri-total.json
    uv run --locked python -m chemcert.collision_total_check out/gri-total.json \
        cache/grimech30.dat cache/thermo30.dat cache/transport.dat

For falloff lines, `--bath N2 --pressures 1 100` (the defaults; atm) sets the gas and the pressures at which a rate above
F k_lim is looked for.

`--no-half` and `--integral "(1,1)*"` give the other definitions. The certificates are 9 kB to 1.1 MB, so they are not in
the repository. The sources of the input files, with hashes, are in `data/inputs.toml`.
