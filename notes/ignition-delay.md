# Do the inconsistent reverse rates of n-heptane change its ignition delay?

**A little.** In LLNL n-heptane 3.1, 301 of the 2014 tested entries have a kf/kr that is off by more than a factor of 10
from Kc of the mechanism's own thermo file somewhere from 500 to 2000 K. We replaced their printed reverse rates by
kf/Kc and computed the ignition delay of a stoichiometric n-heptane/air mixture at 58 conditions, 650 to 1350 K at 13.5
and 41 atm. The delay grows at every condition, by 0.04 to 8.1 %. The largest change is at 825 K and 13.5 atm, and it is
above 5 % only from 775 to 850 K at 13.5 atm. Most of that peak comes from four entries, and two of these are only just
off by more than 10. The entries that are off by factors of a million or more add 0.4 of the 8.1 points.

These are ordinary Cantera simulations: informational, with no certificate. Commands and data are in
[experiments/ignition1](../experiments/ignition1/). The inconsistency itself is the subject of
[detailed-balance.md](detailed-balance.md).

## Method

Homogeneous, adiabatic, constant-volume reactor, ideal gas, phi = 1, air = O2 + 3.76 N2, a grid of 25 K. The delay is
the time of the largest dT/dt. An *entry* is a reaction with an explicit nonzero `REV` rate that is not pressure-dependent;
duplicate lines are summed. To *swap* an entry is to delete its `REV` rate and let Cantera use kf/Kc. Forward rates never
change. Lines with `REV` A = 0, one-way lines and pressure-dependent lines stay as published, except in E.

| Variant | Entries swapped | Number |
|---|---|---|
| A | none, as published | 0 |
| B10 | off by more than 10 somewhere from 500 to 2000 K | 301 |
| B2 | off by more than 2 somewhere in that range | 797 |
| C, control | within 2 in the whole range | 1217 |
| D | all | 2014 |
| E | all, and the 412 lines with `REV` A = 0 made reversible | 2014 + 412 |

"In the whole range" was tested every 25 K. E asks a different question, because A = 0 is a deliberate choice by the authors.

## Result

![Ignition delay and its change against A](../experiments/ignition1/delay.png)

Change of the delay against A, over the 58 conditions:

| Variant | Smallest | Largest | Largest at 41 atm | Conditions above 5 % |
|---|---|---|---|---|
| B10 | +0.04 % (650 K, 41 atm) | **+8.07 %** (825 K, 13.5 atm) | +4.43 % (875 K) | 4 |
| B2 | +0.03 % (650 K, 41 atm) | +6.03 % (825 K, 13.5 atm) | +3.10 % (875 K) | 2 |
| C | −0.89 % (1350 K, 13.5 atm) | +3.31 % (975 K, 13.5 atm) | +3.21 % (1025 K) | 0 |
| D | −0.43 % (1300 K, 13.5 atm) | +7.94 % (825 K, 13.5 atm) | +4.24 % (875 K) | 5 |
| E | −0.43 % (1300 K, 13.5 atm) | +7.96 % (825 K, 13.5 atm) | +4.25 % (875 K) | 5 |

Some of the conditions (all are in `results.csv`):

| T / K | p / atm | Delay of A / ms | B10 | B2 | C | D |
|---|---|---|---|---|---|---|
| 700 | 13.5 | 4.960 | +1.09 % | +0.70 % | +0.11 % | +0.82 % |
| 825 | 13.5 | 2.170 | +8.07 % | +6.03 % | +1.72 % | +7.94 % |
| 900 | 13.5 | 4.544 | +2.53 % | +1.57 % | +2.51 % | +4.16 % |
| 1000 | 13.5 | 2.093 | +1.71 % | +0.54 % | +3.21 % | +3.76 % |
| 1200 | 13.5 | 0.2087 | +2.47 % | +0.29 % | −0.04 % | +0.29 % |
| 700 | 41 | 4.141 | +0.20 % | +0.13 % | +0.02 % | +0.15 % |
| 875 | 41 | 0.5160 | +4.43 % | +3.10 % | +1.04 % | +4.24 % |
| 1000 | 41 | 0.5713 | +1.74 % | +0.82 % | +3.00 % | +3.84 % |
| 1200 | 41 | 0.07139 | +4.07 % | +2.19 % | +0.83 % | +3.04 % |

- **The control matters.** From 925 to 1050 K at 13.5 atm and from 975 to 1075 K at 41 atm, C moves the delay more than
  B10. There B10 says nothing about inconsistency: swapping entries that fit the thermo file well does as much. Around
  825 K, and above about 1150 K, B10 clearly exceeds C.
- **First-stage ignition** (20 conditions) hardly moves: at most 0.01 % for B10 and 0.7 % for D.
- Swapping more entries does not give a larger change. B2 contains all of B10 and moves the delay less: its
  other 496 entries together shorten the delay.

## Which entries cause it

We swapped each of the 301 entries of B10 alone at four conditions. The changes nearly add up: at 825 K and 13.5 atm
their sum is +8.24 %, and all together give +8.07 %. Only 7 to 10 entries change the delay by more than 0.1 %.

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

- **Around 825 K** the methyl ketones matter. The four entries 4132, 4140, 5314 and 5324 (NC4H9COCH3 + CH3O2) alone
  give +5.9 of the 8.1 %. If they keep their printed rates and the other 297 are swapped, the change is at most 4.1 %
  anywhere, and 2.0 % at 825 K and 13.5 atm. For 4132 at 825 K, the reverse rate goes from 1.4e9 to 8.9e9 cm3/(mol s).
- **The peak depends on our threshold.** Entries 4132 and 5314 are off by at most 10.2 and 10.4, at 500 K. With a threshold
  slightly higher they would not be in B10. Without these two, the change at 825 K and 13.5 atm is 3.4 %, not 8.1 %.
- **At high temperature** the largest contributions come from three hexene decompositions and from line 1809, with
  opposite signs. The hexene lines all have kf = 1e16 exp(−71 kcal/mol / RT) 1/s and a constant kr = 1e13 cm3/(mol s).
- **The size of the inconsistency does not predict the effect.** The 46 entries that are off by more than 1e6 add 0.37 % at
  825 K and 13.5 atm, and at most 1.8 % at the four conditions (1225 K, 41 atm).

**Swapped rates that are too fast.** Six entries of B10 get a bimolecular reverse rate above 1e15 cm3/(mol s), roughly the
rate at which molecules collide or more. All are largest at 500 K:

| Line | Reaction | Printed kr at 500 K | kf/Kc at 500 K |
|---|---|---|---|
| 1323 | C3H4-P = C2H + CH3 | 2.3e14 | 1.6e23 |
| 1841 | C4H6 = C2H3 + C2H3 | 1.3e13 | 4.5e19 |
| 2573 | IC4H9O2 + C2H4 = IC4H9O2H + C2H3 | 6.4e6 | 5.1e18 |
| 2253 | SC3H5CO = C3H5-S + CO | 2.4e8 | 2.9e17 |
| 1026 | CH3OCHO = CH3 + OCHO | 1.0e13 | 9.1e16 |
| 3586 | C6H12-3 = CH3 + C5H91-3 | 1.0e13 | 1.3e15 |

For these the printed kr is the more plausible one, so the swap is a poor choice. Ten more entries, swapped only in C, D
and E, are at 1.1e15 to 3.3e15, but there the printed rate is within 6 % of that. The six
together give 1.8 of the 8.1 % at 825 K and 13.5 atm, so they do not cause the peak. At 1100 K and 13.5 atm they give 2.2 of
2.9 %, and at 1225 K and 41 atm 2.4 of 4.1 %, mostly through line 3586. Its swapped rate is above 1e15 only near 500 K; at
1225 K it is 1.3e14, 13 times the printed one.

## Checks

- **Conversion.** `ck2yaml` after the nine card repairs and the first-duplicate rule of detailed-balance.md. From Cantera's
  own rate and equilibrium constants at 1000 K, 1092 of the 2014 entries are within 1.1, 1556 within 2, and 187 are off by
  more than 10. The residuals agree with those of `chemcert` to 1.3e-13 at 500, 1000 and 2000 K.
- **Variants.** Each contains exactly the intended entries, and all other rate constants are bit-identical to A. Every
  swapped kr equals kf/Kc to 1.4e-14 in ln kr. The 5 entries made of duplicate lines and the 11 with a third body were
  checked separately. The merge check tests the builder on a made-up mechanism with a rate computed by hand.
- **Tolerances.** rtol 1e-8, atol 1e-18 kmol for a reactor of 1 m3. With both 100 times smaller, the delays of A and B10
  change by at most 0.0003 % (700, 825 and 1200 K at 13.5 atm, 850 K at 41 atm). A first try with rtol 1e-6 and atol 1e-14
  was off by 1 % at 700 K. The single swaps use rtol 1e-6 and atol 1e-18.
- **Solver.** The preconditioned and the dense solver agree to 0.0001 % at 825 and 1200 K, 13.5 atm.
- **Conservation.** Elements to 8e-10 (relative), internal energy to 1.2e-7 RT.
- **Definition of the delay.** The largest d[OH]/dt and the time when T has risen by 400 K give the same picture: the
  largest change of B10 is 8.07 and 8.05 %. The peak of [OH] is no marker here: at 41 atm it can come long after ignition.
- **End state.** After 100 s, compared with the equilibrium at the same U and V:

| Start | A: T − T_eq | D | E | A: CH4 / equilibrium | D | E |
|---|---|---|---|---|---|---|
| 1200 K, 13.5 atm | −3.64 K | −0.003 K | −0.03 K | 0.76 | 0.87 | 0.999 |
| 850 K, 41 atm | −2.71 K | −0.04 K | −0.08 K | 0.76 | 0.86 | 0.998 |

  A stays off equilibrium, as expected if kf/kr differs from Kc. D comes much closer. CH4 stays low in D but not
  in E, so the lines with `REV` A = 0 are what holds it down.

## Limits

- Replacing kr is our choice. An inconsistent entry does not say whether kf, kr or the thermo data is at fault. Changing kf
  or the thermo data instead could move the delay by more or less, and we did not try it.
- The swap makes these entries consistent with this one thermo file. It does not make them correct, and no variant is a
  better mechanism.
- A shift between A and B says nothing about agreement with experiments. We did not compare with measurements.
- One mechanism, one mixture, one reactor model. Other quantities, such as species profiles or flame speeds, may react
  differently, and so may smaller molecules, lean or rich mixtures and other pressures.
- The 301 entries were swapped alone at four conditions only. We did not look for the entries that cause the change in C.
