# Rate constants against the collision limit, over a whole temperature range

2026-12-28. Made with `chemcert.collision`; the commands are at the end.

For each reaction direction with two reactant molecules we ask: is k(T) <= F k_lim(T) at every T in [Ta, Tb]? The user
gives F, Ta and Tb. The answer is VERIFIED (proved on pieces that cover the range), REFUTED (proved false at one exact
temperature) or UNKNOWN. Each comes with a certificate that a separate small program checks.

Other tools compare rate constants with the collision limit at sample temperatures, so finding rates above it is not a
result in itself. What we add is the whole range and the certificate. We found no precedent for that in what we read
([prior-art.md](prior-art.md)).

**What a verdict means.** k_lim is a model, not a law of nature. Long-range attraction can make a true capture rate
somewhat larger. REFUTED says "exceeds F times the Lennard-Jones collision rate", not that the rate is impossible or the
mechanism wrong. If a reverse rate kf/Kc is large, the cause can be kf or the thermo data; the check does not say which.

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
the same sigma and eps, and agrees within 2 %. Killingsworth et al. quote 2.9e15 cm3/(mol s) as the rate that Chen et al.
(2017) used, for H + n-dodecane at 2500 K. With the transport data of JetSurF we get 2.46e15, or 2.22e15 with (1,1)*. We
do not know which sigma and eps Chen et al. used, so we cannot explain the difference.

## Method

ln k and ln Kc are a constant + q ln T + r/T + a polynomial in T. The search picks T for the largest ratio in floating
point, then a list of temperatures that splits the range, also at every Tmid. The checker reads the input files itself.
It proves the upper bound on each piece with the mean value theorem in 256-bit ball arithmetic, and the lower bound at
the one T. At Tmid, where Kc can jump, the thermo data of both sides must satisfy the bound. The two bounds on the
largest ratio are about 1 % apart. No verdict in the runs below was UNKNOWN.

DUPLICATE lines are summed, also with a negative A. Any lines with the same reactants and products are treated as one
sum. For falloff reactions the high-pressure rate constant is tested as a class of its own: a violation there concerns
only the limit P -> infinity.

All numbers are exact as printed. For each REFUTED direction the certificate also has a lower bound that holds for all
rate, thermo and transport numbers that round to the printed digits (atomic weights and Tmid stay exact). All REFUTED
verdicts below survive this except one: JetSurF, 300-2500 K, F = 1, reverse from thermo.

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
C5H11-3, C4H6CHO1-43, C4H6CHO1-44, NC4H9COCH3; iC4H5, C4H6). We do not choose between them. Where the thermo file repeats
a species we use the first entry. Four real entries of the JetSurF thermo file cannot be read in the CHEMKIN columns and
are left out: C(S), HCCOH, lC6H9, cC6H9. The output lists all of this.

### Ten largest ratios, 500-2000 K

Lower bounds of the largest k/k_lim, without the high-pressure limits, at the temperature in K. The LLNL hydrogen
mechanism stays below 0.3 (0.48 on 300-2500 K).

| GRI-Mech 3.0 | LLNL n-heptane 3.1 | JetSurF 2.0 |
|---|---|---|
| 4.02 at 2000: OH+H2O2=>HO2+H2O, 159f+161f | 16.7 at 500: OCHO+OH=>HO2CHO, 247r | 1.06e12 at 500: HO2+SXC5H11=>NC5H12+O2, 2187r |
| 2.48 at 500: C2H+OH=>C2H2+O, 47r | 11.4 at 500: OH+SC4H9O=>SC4H9O2H, 2035r | 1.51e8 at 500: H2O2+SXC5H11, 2190r |
| 0.849 at 500: HCCO+O, 53f | 8.31 at 500: C7H15O-2+OH, 4871r | 7.41e6 at 500: OH+SXC5H11, 2196r |
| 0.708 at 500: CH+CH2O, 214f | 8.31 at 500: C7H15O-3+OH, 4873r | 3.97e5 at 500: H2+SXC5H11, 2193r |
| 0.687 at 500: CH2CHO+O, 419f | 8.31 at 500: C7H15O-4+OH, 4875r | 1870 at 500: CH4+SXC5H11, 2199r |
| 0.479 at 500: CH+H, 77f | 7.28 at 500: C6H13O-1+OH, 3835r | 53.3 at 500: H2O+SXC5H11, 2184r |
| 0.461 at 500: C2H5+O, 393f | 6.51 at 2000: H2O2+PC2H4COC2H3, 4194r | 18.5 at 1032: C5H5O(2,4)+H=>C5H5+OH, 2035r |
| 0.408 at 500: CN+O, 316f | 6.24 at 500: C7H15O-1+OH, 4869r | 3.28 at 500: CH3TXcC6H10+HO2, 4598r |
| 0.393 at 500: CH+HCCO, 215f | 6.08 at 500: CH3COCH2O+OH, 892r | 3.19 at 500: C5H5O(2,4)+O, 2030r |
| 0.387 at 500: NNH+O, 306f | 5.20 at 500: OCH2OCHO+OH, 1006r | 2.71 at 2000: OH+cC6H12, 4880f |

The number is the line in the mechanism file, f is forward and r reverse.

### The largest ones, one by one

We looked up the largest ones in the files. All are printed there. We found no error in our reader or units. We recomputed
JetSurF 2187r and GRI 159f+161f with separate code from numbers typed in from the files, and got the same ratios.

- **JetSurF, all six reverse rates that consume SXC5H11 (2-pentyl).** Line 2187 is `NC5H12+O2 = SXC5H11+HO2 8.00E+13 0.00
  47590.0`, an ordinary forward rate. The large part is the thermo card of SXC5H11 (`Thermdat.txt`, lines 635-638). Its a6
  is 1.884e4 K, against 3407 K for 3-pentyl (S2XC5H11) and 4716 K for 1-pentyl (PXC5H11). The cards put the enthalpy of
  2-pentyl at 298 K at 41.5 kcal/mol and that of 3-pentyl at 11.2. We infer that this card is wrong; the check itself
  does not show that.
- **GRI, OH+H2O2=>HO2+H2O.** Line 161 of the pair, `1.700E+18 .000 29410.00`, dominates at 2000 K.
- **GRI, C2H+OH=>C2H2+O.** Line 47, `4.600E+19 -1.410 28950.00` for O+C2H2, divided by Kc.
- **n-heptane, 247r.** `REV/ 3.856E+08 1.532 -6.372E+03`: the negative activation energy makes the rate large at low T.
  2035r (`-5.752E+03`) and 4871r, 4873r, 4875r (`-6.922E+03`) have the same form.
- **High-pressure limits.** The largest is n-heptane 1589r, CH3+NC3H7(+M)=>C4H10(+M): 5610 at 500 K, 1.3e9 at 300 K. The
  file has `4.280E+14 0.000 6.990E+04` for the decomposition, with its REV line commented out, so we divide by Kc. Next is
  765f, C2H+H(+M)=>C2H2(+M), 177 at 500 K. That line has A = 1.000E+17 and temperature exponent 0.000. GRI (line 119) and
  JetSurF (line 723) have the same A, LOW and TROE numbers with exponent -1.000, and stay below 1. It looks as if the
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

## Limits

- Only these four mechanisms, and only at F = 1, 2, 10, 100.
- We did not test the sum over all reactions of A + B, whatever the products, which the collision rate also bounds. The
  certificate format allows it: an item is a sum of channels with the same reactants. Of the tools we read, RMG and
  ChemCheck test each reaction separately, and we saw none that tests this sum.
- Not supported, and listed in the output: PLOG, Chebyshev, other rate forms, FORD/RORD orders, non-integer coefficients,
  charged reactants (their capture rates can be far larger). None of these four mechanisms had a direction left out for
  one of these reasons.
- For falloff reactions only P -> infinity is tested, not a finite pressure.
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

`--no-half` and `--integral "(1,1)*"` give the other definitions. The certificates are 9 kB to 1.1 MB, so they are not in
the repository. The sources of the input files, with hashes, are in `data/inputs.toml`.
