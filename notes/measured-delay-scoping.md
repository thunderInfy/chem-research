# A measured methane ignition delay to test GRI-Mech 3.0 against: scoping

**Result.** Not computed yet. This version fixes the measurement; no candidate has been simulated.

## 1. The measurement

**Selection rule**, applied in this order: (1) the definition of ignition can be computed from the model's own variables; (2) the authors state
the uncertainty of the delay, of T5 and of p5; (3) the delay is short, so that a drift of p5 matters little; (4) not an optimisation target of
GRI-Mech 3.0; (5) a simple mixture. Only tabulated values, read in the original.

**Chosen: Pryor et al. 2017 [1], mixture 1, 1770 K.** 3.5 % CH4, 7 % O2, 89.5 % Ar; p5 = 0.737 atm. Measured delay **477.0 µs** from the pressure
(tangent of largest slope back to the baseline) and 485.0 µs from CH4 (time to 1/3 of its initial mole fraction). Stated: "around 2%" for T5 and for p5,
"leading to typical uncertainties of around 20%" for the delay; no confidence level. Side wall, 2 cm from the end wall; time zero from the
schlieren spike of the reflected shock. It is the only source we could read that passes (1) and (2). Of its four CO2-free shots this one has the shortest delay, which is rule (3).

**Runner-up: Shao et al. 2018 [2], 1576 K, 14.9 atm** (1.96 % CH4, 3.92 % O2, Ar): 416 µs from the pressure. Fails (2): no uncertainty of p5 is stated. Computed for comparison only; it cannot change the decision.

| Source | Mixture; T5; p5 | Definition | Stated: delay; T5; p5 | dp5/dt | Rule |
|---|---|---|---|---|---|
| **Pryor 2017 [1]**, Tables 1, 2 | CH4/O2/Ar, phi 1; 1672–1770 K; 0.63–0.78 atm | six, tabulated apart; pressure tangent and CH4 to 1/3 are computable | ~20 %; ~2 %; ~2 % | not stated; "~0" for the same tube in [3] | passes all |
| Shao 2018 [2], appendix | CH4/O2/Ar, phi 1, 2; 1420–1782 K; 13–58 atm | pressure, CH4 and OH* tangents, tabulated apart | 10 % (15 % below 100 µs); 1 %; not stated | at most 2 %/ms | fails (2) |
| Koroglu 2016 [3], Table 2 | CH4/O2/Ar without CO2, phi 1; 1577–2144 K; 0.84–0.89 atm | CH* tangent only | 12 to 18 %; < 1 %; < 1 % | "~0" | fails (1) |
| Brabbs 1986 [4] | CH4/O2/Ar, phi 0.5–2; 1500–1920 K | first visible rise of pressure, by eye; 3700 Å emission | 10–15 µs in reading; T5, p5 not found (tables not read) | not found | fails (1), (2) |
| Stanford database [5]: Petersen 1996, 1999; Davidson 2012 | CH4/O2/Ar or N2; 13–260 atm | pressure rise to the baseline, or one unlabelled column | not stated in the database | – | fails (2); Petersen's 1995 data are targets |
| Seery 1970; Spadaccini 1994; Frenklach 1984 | – | – | not read | – | targets, or other fuels |
| Merhubi 2016 (10.1016/j.fuel.2016.03.016) | 4 % CH4, 4 % O2, Ar | largest dp/dt (from ChemKED) | original behind a paywall: uncertainty of p5 missing | 3 %/ms (ChemKED) | not read |
| Aul 2013, Burke 2015, Mathieu 2015, Levy 2006, Huang 2004 | see ChemKED | – | originals behind a paywall, uncertainties missing | – | not read |

"Not read" means that a better point may exist there. The GRI target list (text30.html) has none of [1]–[3], which are 17 years or more younger.

**Doubts about the chosen point, noted before computing.**
- The delay uncertainty is "typical", and the paper gives it as 20 % (p. 8, caption of Fig. 7) and as 25 % (p. 17, inside Fig. 7). It also seems to *contain* the effect of T5 and p5.
- The first paper on the same tube [3] states less: < 1 % for T5 and p5, 12 to 18 % for the delay.
- Fig. 6 labels the 1687 K shot with p5 = 0.737 atm, Table 1 says 0.756 there and 0.737 at 1770 K. One of them is wrong, by 2.6 %.
- 20 to 30 µs of the measured delay is a visible flame crossing the tube (Fig. 8), so the gas is not uniform.

**Published GRI-Mech 3.0 predictions we have seen, so the choice was not blind.** Fig. 7 of [1] compares the CH*-type delays of these four shots with
GRI-Mech 3.0 at 0.73 atm: the curve lies below all four points, inside or near the error bars. For one shot of mixture 1 the CH4 decay
time of GRI-Mech 3.0 is off by 213 µs (p. 26). [3] gives 1090.1 µs for this mixture at 1600 K and 1 atm. So we expect a model delay that is too short, by an amount comparable to the uncertainty.

## Sources

All accessed 2026-12-28.
1. O. Pryor, S. Barak, B. Koroglu, E. Ninnemann, S. S. Vasu, Combust. Flame 180 (2017) 63–76, doi:10.1016/j.combustflame.2017.02.020; accepted manuscript, osti.gov/pages/servlets/purl/1343790
2. J. Shao, D. F. Davidson, R. K. Hanson, Fuel 225 (2018) 370–380, doi:10.1016/j.fuel.2018.03.146; accepted manuscript, osti.gov/pages/servlets/purl/1538299
3. B. Koroglu, O. M. Pryor, J. Lopez, L. Nash, S. S. Vasu (2016), accepted manuscript, osti.gov/servlets/purl/1329522
4. T. A. Brabbs, T. F. Robertson, NASA TM-87268 (1986)
5. Fundamental Kinetics Database Using Shock Tubes, stacks.stanford.edu/file/druid:kb621cw6967
