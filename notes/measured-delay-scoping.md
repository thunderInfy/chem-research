# A measured methane ignition delay to test GRI-Mech 3.0 against: scoping

**Result.** Not computed yet. This version fixes the measurement, the claim and the rule; no candidate has been simulated.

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

**Published GRI-Mech 3.0 predictions we have seen, so the choice was not blind.** Fig. 7 of [1] compares the emission delays of these four shots with
GRI-Mech 3.0 at 0.73 atm: the curve lies below all four points, inside or near the error bars. For the 1687 K shot the CH4 decay
time of GRI-Mech 3.0 is off by 213 µs (p. 26). Fig. 14 shows it at our shot too, by eye near 380 µs against the measured 485 µs. [3] gives 1090.1 µs for this mixture at 1600 K and 1 atm. So we expect a model delay that is too short, by an amount comparable to the uncertainty.

## 2. The claim and the rule (fixed before the first simulation)

**Model M(T5, p5).** GRI-Mech 3.0 as printed (thermo30.dat and grimech30.dat, SHA-256 in `data/inputs.toml`), ideal gas, homogeneous, adiabatic, constant volume; at t = 0 the
mole fractions 0.035 CH4, 0.07 O2, 0.895 Ar, temperature T5, pressure p5. **Delay τ(T5, p5)** = t* − (p(t*) − p5)/p'(t*), where t* is the time of the largest p' in (0, 3 ms].
The measured value is D = 477.0 µs and the window W = [0.8 D, 1.2 D] = [381.6, 572.4] µs.

- **(N) nominal:** τ(1770 K, 0.737 atm) ∈ W.
- **(E) consistent:** there are T5 in 1770 K ± 2 % and p5 in 0.737 atm ± 2 % with τ(T5, p5) ∈ W.
- **(R) refuted:** for all such T5 and p5, τ(T5, p5) ∉ W. This is the negation of (E).

**We recommend deciding (N)**, and stating (E) when (N) is true, because it follows. One certificate decides (N) either way. What each outcome lets us say:
*N true:* the model agrees with this measurement at its printed conditions, so (E) holds too. *N false:* it misses the stated window at the printed conditions; this is not a
refutation, because T5 may be off. *N false, E true:* needs a second certificate at another T5. *R:* needs a bound on τ over a box ± 2 % wide. Our tube is about 1e-10 wide, so covering
the box with tubes is hopeless (about 1e8 per direction). It would take a proof that τ is monotone in T5 and p5 (sign of the derivatives of τ, enclosed over boxes far wider than today's), then two corners.

What a rigorous check has to enclose. Today's checker does only the first line.

| Definition | To enclose |
|---|---|
| T reaches T0 + rise | one crossing, and none before |
| CH4 mole fraction reaches 1/3 (or another threshold) | the same for x_CH4/Σx; both are state variables, so it is the smallest change |
| Half of a peak | the peak value (a zero of a derivative, and that no later or earlier value is larger), then a crossing |
| Largest dp/dt | p'' = 0 at t*, one sign change there, and p' smaller everywhere else in (0, 3 ms], including after ignition |
| **Tangent to the baseline (this claim)** | the same, then p and p' at t*. To first order τ does not lose the error of t*: dτ/dt* = (p − p5) p''/p'^2 = 0 at t* |

p = RT Σc at constant volume, so p' comes from f and p'' from J f. The tube has to go on past t*, where T is higher and the change fastest.

**Assumptions.** Constant volume, although dp5/dt is only known as "~0" from another shot in the same tube; uniform state behind the shock, although Fig. 8 shows a flame front;
no impurities (gases ≥ 99.99 %); vibrational equilibrium at t = 0; the composition as printed, no uncertainty stated; 2 % and 20 % are read as bounds, while the source only says "average" and "typical".
The 20 % seems to contain the effect of T5 and p5 already. So (E) counts them twice and is easy to satisfy, and (R) would be strong.

**Expected before computing, from measured slopes only:** Table 2 of [3] at 1663 and 1792 K gives d ln τ/d ln T ≈ −13 at 1770 K, so ± 2 % in T5 is about ± 27 % in τ. That is more than the window. If so, no mechanism
within a factor of about 0.6 to 1.6 of the data can fail (R) or pass over the whole box, here or in any shock tube that knows T5 to 2 %.

**Go/no-go rule for a certificate of (N).** Let r = τ/D and the margin m = distance of r from the nearer end of the window, in per cent of D. Go only if all of these hold:
1. **Margin:** m is larger than the sum of the absolute effects of a typical dp5/dt of 3 %/ms, constant pressure instead of constant volume, the rounding of the printed T5 and p5 (0.5 K, 0.0005 atm), and numerics. Otherwise the outcome is decided by what the model leaves out.
2. **Same outcome** (in or out) with the 25 % window, with p5 = 0.756 atm (the label problem), and with CH4 to 1/3 against its measured 485.0 µs (the same 20 % assumed).
3. **Feasible:** T stays in one NASA range of every species that is not constant, up to t* and to the end of the tube. The true growth of an error up to t*, scaled as in `validated-ignition.md`, is at most 10 times the 354 of the certified case.
4. **Cost:** at most 20 CPU hours for finding and checking together. Estimate: 2.8 h (89 + 78 min measured) × (growth over 354, at least 1) × (end of the tube over 1.10 ms, at least 1) × 2 for the new event. The factors are judgement.

Go for (R): only if τ is outside W by more than the sum in 1 at every point of a 9 × 5 grid over the box. The runner-up is judged by nothing; it is shown for comparison.

## Sources

All accessed 2026-12-28.
1. O. Pryor, S. Barak, B. Koroglu, E. Ninnemann, S. S. Vasu, Combust. Flame 180 (2017) 63–76, doi:10.1016/j.combustflame.2017.02.020; accepted manuscript, osti.gov/pages/servlets/purl/1343790
2. J. Shao, D. F. Davidson, R. K. Hanson, Fuel 225 (2018) 370–380, doi:10.1016/j.fuel.2018.03.146; accepted manuscript, osti.gov/pages/servlets/purl/1538299
3. B. Koroglu, O. M. Pryor, J. Lopez, L. Nash, S. S. Vasu (2016), accepted manuscript, osti.gov/servlets/purl/1329522
4. T. A. Brabbs, T. F. Robertson, NASA TM-87268 (1986)
5. Fundamental Kinetics Database Using Shock Tubes, stacks.stanford.edu/file/druid:kb621cw6967
