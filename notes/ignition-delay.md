# Do the inconsistent rates of n-heptane change its ignition delay?

**Somewhat, and it depends on which rate is replaced.** In LLNL n-heptane 3.1, 301 of the 2014 tested entries have a
kf/kr that is off by more than a factor of 10 from Kc of the mechanism's own thermo file somewhere from 500 to 2000 K.
Either rate can be changed to remove this. We did both, for a stoichiometric n-heptane/air mixture at 58 conditions, 650
to 1350 K at 13.5 and 41 atm:

- With the **reverse** rates replaced by kf/Kc, the ignition delay grows by 0.04 to 8.1 %, most at 825 K and 13.5 atm.
- With the **forward** rates replaced by kr·Kc, it changes by −2.2 to +14.3 %, most at 950 K and 41 atm. This net change
  hides larger opposite ones: one entry alone shortens the delay by up to 11.8 %; without it the rest give up to 18.0 %.

The two choices peak at different temperatures and through different entries. These are ordinary Cantera simulations:
informational, with no certificate. Commands and data are in [experiments/ignition1](../experiments/ignition1/). The
inconsistency itself is the subject of [detailed-balance.md](detailed-balance.md).

## Method

Homogeneous, adiabatic, constant-volume reactor, ideal gas, phi = 1, air = O2 + 3.76 N2, a grid of 25 K. The delay is
the time of the largest dT/dt. An *entry* is a reaction with an explicit nonzero `REV` rate that is not
pressure-dependent; duplicate lines are summed. To *swap* an entry is to delete one of its two rates and let Cantera compute it from the other
and Kc. Lines with `REV` A = 0, one-way lines and pressure-dependent lines stay as published, except in E.

| Variant | Entries swapped | Number | Rate replaced |
|---|---|---|---|
| A | none, as published | 0 | |
| B10 | off by more than 10 somewhere from 500 to 2000 K | 301 | kr |
| B10f | the same as B10 | 301 | kf |
| B2 | off by more than 2 somewhere in that range | 797 | kr |
| C, control | within 2 in the whole range | 1217 | kr |
| Cf, control | the same as C | 1217 | kf |
| D | all | 2014 | kr |
| E | all, and the 412 lines with `REV` A = 0 made reversible | 2014 + 412 | kr |

"In the whole range" was tested every 25 K. E asks a different question: A = 0 is a deliberate choice by the authors.

## Result

![Ignition delay and its change against A](../experiments/ignition1/delay.png)

Change of the delay against A, over the 58 conditions. Every run ignited.

| Variant | Lowest | Highest | Highest at 41 atm | Conditions above 5 % |
|---|---|---|---|---|
| B10 | +0.04 % (650 K, 41 atm) | **+8.07 %** (825 K, 13.5 atm) | +4.43 % (875 K) | 4 |
| B10f | −2.24 % (1350 K, 13.5 atm) | **+14.28 %** (950 K, 41 atm) | +14.28 % (950 K) | 23 |
| B2 | +0.03 % (650 K, 41 atm) | +6.03 % (825 K, 13.5 atm) | +3.10 % (875 K) | 2 |
| C | −0.89 % (1350 K, 13.5 atm) | +3.31 % (975 K, 13.5 atm) | +3.21 % (1025 K) | 0 |
| Cf | −1.90 % (950 K, 41 atm) | +1.49 % (800 K, 13.5 atm) | +0.65 % (650 K) | 0 |
| D | −0.43 % (1300 K, 13.5 atm) | +7.94 % (825 K, 13.5 atm) | +4.24 % (875 K) | 5 |
| E | −0.43 % (1300 K, 13.5 atm) | +7.96 % (825 K, 13.5 atm) | +4.25 % (875 K) | 5 |

Some of the conditions (all are in `results.csv`):

| T / K | p / atm | Delay of A / ms | B10 | B10f | C | Cf |
|---|---|---|---|---|---|---|
| 700 | 13.5 | 4.960 | +1.09 % | +1.94 % | +0.11 % | +0.56 % |
| 825 | 13.5 | 2.170 | +8.07 % | +0.82 % | +1.72 % | +1.23 % |
| 900 | 13.5 | 4.544 | +2.53 % | +9.95 % | +2.51 % | −1.34 % |
| 1000 | 13.5 | 2.093 | +1.71 % | +4.73 % | +3.21 % | +0.39 % |
| 1200 | 13.5 | 0.2087 | +2.47 % | −0.14 % | −0.04 % | −0.51 % |
| 700 | 41 | 4.141 | +0.20 % | +5.35 % | +0.02 % | +0.53 % |
| 875 | 41 | 0.5160 | +4.43 % | +9.17 % | +1.04 % | −0.09 % |
| 950 | 41 | 0.6992 | +2.39 % | +14.28 % | +2.16 % | −1.90 % |
| 1200 | 41 | 0.07139 | +4.07 % | +2.89 % | +0.83 % | −0.40 % |

- **The control.** Every rate replaced in C and Cf moves by less than a factor of 2, so a small effect was to be expected
  and only a large one would tell us something. It is up to 3.3 % for C and 1.9 % for Cf. From 925 to 1050 K at 13.5 atm
  and from 975 to 1075 K at 41 atm, C moves the delay more than B10, so there B10 says nothing about inconsistency.
  B10f exceeds Cf in size at all but five conditions (800, 825 and 1200 K at 13.5 atm, 1325 and 1350 K at 41 atm).
- **First-stage ignition** (20 conditions) moves by at most 0.01 % for B10, but by up to 14.2 % for B10f (900 K, 41 atm).
- Swapping more entries does not give a larger change. B2 contains all of B10 and moves the delay less.

## Which entries cause it

We swapped each of the 301 entries alone, at four conditions for B10 and at six for B10f.

**Reverse rates replaced (B10).** The changes nearly add up: at 825 K and 13.5 atm their sum is +8.24 %, and all together
give +8.07 %. Only 7 to 10 entries change the delay by more than 0.1 %.

| Line | Reaction | (kf/kr)/Kc at 500, 825, 1225 K | 825 K, 13.5 atm | 875 K, 41 atm | 1100 K, 13.5 atm | 1225 K, 41 atm |
|---|---|---|---|---|---|---|
| 4132 | NC3H7COCH3 + HO2 = NC3H7COCH2 + H2O2 | 10.2, 6.5, 5.4 | +4.21 % | +2.09 % | | |
| 4140 | NC3H7COCH3 + CH3O2 = NC3H7COCH2 + CH3O2H | 22, 8.9, 5.6 | +1.17 % | +0.61 % | | |
| 5314 | NC4H9COCH3 + HO2 = NC4H9COCH2 + H2O2 | 10.4, 6.6, 5.5 | +0.50 % | +0.31 % | | |
| 1026 | CH3OCHO = CH3 + OCHO | 9100, 170, 27 | +0.51 % | +0.21 % | | |
| 3586 | C6H12-3 = CH3 + C5H91-3 | 129, 24, 13 | +1.22 % | +0.70 % | +1.78 % | +1.73 % |
| 1809 | C4H71-3 = C4H6 + H | 0.019, 0.061, 0.11 | | | −0.93 % | −1.12 % |
| 3582 | C6H12-1 = NC3H7 + C3H5-A | 14, 5.3, 4.0 | +0.22 % | +0.23 % | +0.41 % | +0.84 % |
| 3584 | C6H12-2 = C2H5 + C4H71-3 | 21, 7.3, 5.5 | | | +0.47 % | +0.66 % |

An empty cell means that the entry is not among the largest there; `singles.csv` has every change of 0.02 % or more.
The methyl ketones 4132, 4140, 5314 and 5324 (NC4H9COCH3 + CH3O2) alone give +5.9 of the 8.1 %; without them the change
is at most 4.1 % anywhere. Entries 4132 and 5314 are off by at most 10.2 and 10.4, so **this peak depends on our
threshold**: without these two, the change at 825 K and 13.5 atm is 3.4 %.

**Forward rates replaced (B10f).** Other entries matter, 19 to 53 of them change the delay by more than 0.1 %, and they
do not add up: at 950 K and 41 atm the sum is +11.0 %, and all together give +14.3 %.

| Line | Reaction | kf at 825 K, printed → kr·Kc | 825 K, 13.5 atm | 900 K, 13.5 atm | 875 K, 41 atm | 950 K, 41 atm | 1225 K, 41 atm |
|---|---|---|---|---|---|---|---|
| 882 | CH3COCH2 = CH2CO + CH3 | 6.1e5 → 1.4e3 | −11.78 % | −1.22 % | −6.45 % | −0.78 % | +0.04 % |
| 1549 | C3H5O + O2 = C2H3CHO + HO2 | 2.6e10 → 1.6e13 | +6.63 % | +6.21 % | +3.58 % | +4.94 % | −0.06 % |
| 1831 | C4H71-3 + C2H5O2 = C4H7O + C2H5O | 7.9e12 → 1.7e16 | −3.76 % | −2.35 % | −2.26 % | −2.08 % | −2.12 % |
| 4347 | NC7H16 + C7H15O2-2 = C7H15-2 + C7H15O2H-2 | 1.6e8 → 2.7e4 | | +0.53 % | +1.31 % | +1.07 % | |
| 1805 | C4H71-4 = C2H4 + C2H3 | 490 → 110 | +1.80 % | +1.14 % | +1.13 % | +1.19 % | +0.79 % |
| 1837 | C4H7O = CH3CHO + C2H3 | 7.4e9 → 3.9e3 | +1.00 % | +0.59 % | +0.76 % | +0.65 % | +2.54 % |
| 1839 | C4H7O = C2H3CHO + CH3 | 7.4e9 → 7.3e6 | −0.97 % | −0.58 % | −0.74 % | −0.64 % | −2.40 % |
| 1809 | C4H71-3 = C4H6 + H | 10 → 170 | | | | | −3.46 % |

Units are 1/s or cm3/(mol s). Of the entries in the B10 table, only 1809 and 3582 matter here too. The ketones, 1026 and
3586 change the delay by less than 0.02 %.

- **The peroxy lines.** Line 4347 is one of 16 similar lines, NC7H16 + C7H15O2 = C7H15 + C7H15O2H (4337 to 4367), all
  off by 3e5 to 7e5 at 500 K. Together they give +11.1 % at 875 K and 41 atm. With their printed rates kept, B10f
  changes the delay by less than 0.7 % from 650 to 850 K at 41 atm, instead of 5.0 to 8.3 %.
- **The peak at 950 K and 41 atm** falls from 14.3 to 9.1 % without line 1549, to 5.4 % without the 16 lines, and to
  0.5 % without both. But then the entries that shorten the delay are left over: −9.4 % at 850 K and 13.5 atm.
- **Line 882** alone hides much of the effect. Without it the change is +13.9 instead of +0.8 % at 825 K and 13.5 atm,
  and at most +18.0 % (900 K, 41 atm).
- **The size of the inconsistency does not predict the effect**, for either choice. The 46 entries off by more than 1e6
  add 0.37 % to B10 at 825 K and 13.5 atm. Line 1329, off by 2e21, moves B10f by less than 0.01 %.

**Swapped rates that are too fast.** Some swaps give a bimolecular rate above 1e15 cm3/(mol s), roughly the rate at
which molecules collide or more, or a unimolecular one above 1e16 1/s. For these the printed rate is the more plausible
one, so the swap is a poor choice. The [experiment's README](../experiments/ignition1/README.md#swapped-rates-that-are-too-fast)
lists them with the printed values.

- **B10 has six**, among them 1026 and 3586. They give 1.8 of the 8.1 % at 825 K and 13.5 atm, so they do not cause the
  peak, but 2.4 of 4.1 % at 1225 K and 41 atm, mostly through 3586. That rate is above 1e15 only near 500 K.
- **B10f has 14**, among them 1831 but not 882, 1549 or the peroxy lines. The fastest, 1363 (C3H4-A + HO2 = C2H4 + CO +
  OH), goes from 7.6e5 to 3.1e26 at 500 K. They do not cause the peak, they reduce it: without them the largest change is
  **+16.3 %** instead of +14.3 %, at the same condition. Alone they shorten the delay by 2.7 to 4.5 % at the four
  conditions of the B10 table.

## Checks

- **Conversion.** `ck2yaml` after the nine card repairs and the first-duplicate rule of detailed-balance.md. From Cantera's
  own rate and equilibrium constants at 1000 K, 1092 of the 2014 entries are within 1.1, 1556 within 2, and 187 are off by
  more than 10. The residuals agree with those of `chemcert` to 1.3e-13 at 500, 1000 and 2000 K.
- **Variants.** Each contains exactly the intended entries, and all other rate constants are bit-identical to A. Every
  replaced rate equals kf/Kc or kr·Kc to 1.4e-14 in ln k. The 5 entries made of duplicate lines and the 11 with a third
  body were checked separately, for both choices. The merge check tests the builder on a made-up mechanism by hand.
- **Repeat.** A second run of A, B10, B2, C and D from an empty directory gave the same 290 delays in all 7 digits kept.
- **Tolerances.** rtol 1e-8, atol 1e-18 kmol for a reactor of 1 m3. With both 100 times smaller, the delays change by at
  most 0.0003 %: A, B10 and B10f at 700, 825 and 1200 K, 13.5 atm, and 850 K, 41 atm; A and B10f at the two peaks of B10f;
  A, C and Cf at 975 K, 13.5 atm, and 1025 K, 41 atm. The single swaps use rtol 1e-6 and atol 1e-18.
- **Solver.** The preconditioned and the dense solver agree to 0.0001 % at 825 and 1200 K, 13.5 atm (A and B10).
- **Conservation.** Elements to 8e-10 (relative), internal energy to 1.8e-7 RT.
- **Definition of the delay.** With the largest d[OH]/dt, or the time when T has risen by 400 K, the largest change is
  8.07 and 8.05 % for B10, and 14.28 and 14.40 % for B10f.
- **End state.** After 100 s from 1200 K and 13.5 atm, A is 3.64 K below the equilibrium at the same U and V, D 0.003 K
  and E 0.03 K. From 850 K and 41 atm it is 2.71, 0.04 and 0.08 K. A stays off equilibrium, as expected if kf/kr differs
  from Kc. CH4 ends at 0.76 of its equilibrium value in A, 0.86 to 0.87 in D and 0.998 or more in E, so the lines with
  `REV` A = 0 are what holds it down in D. We did not run this for B10f and Cf.

## Limits

- An inconsistent entry does not say whether kf, kr or the thermo data is at fault. B10 always blames kr and B10f always
  kf. We did not mix the two, entry by entry, or change the thermo data. As single entries act in opposite directions, a
  mixture could move the delay by more than either.
- A swap makes these entries consistent with this one thermo file. It does not make them correct, and no variant is a
  better mechanism than another.
- A small effect means that this delay hardly depends on these rates. It does not mean that the inconsistency is harmless.
- A shift against A says nothing about agreement with experiments. We did not compare with measurements.
- One mechanism, one mixture, one reactor model. Other quantities, such as species profiles or flame speeds, may react
  differently, and so may smaller molecules, lean or rich mixtures and other pressures.
- We ranked single entries at four or six conditions only, and not those of C and Cf. We know which entries move the
  delay, not why.
