# Methane in a jet-stirred reactor, to test GRI-Mech 3.0 against: scoping

**Result: no-go, for all seven measured species, by the rule fixed in advance (§2).** At the chosen point (Song et al. 2019, 1 % CH4 and 1 % O2 in Ar, 1175 K,
107 kPa, 1.5 s) the model lies 4 K above its own ignition temperature, 1171 K. The stated ±5 K therefore covers both an almost unreacted and a burnt steady state, and no
measured mole fraction there tells right from wrong kinetics. A lead, **found only after seeing the results**: with 4 % O2 at 1025 K the model has burnt 98 % of the methane and the gas in
the experiment has hardly reacted. T, p, τ and inlet do not explain that; one rate constant inside its published limits does. All model numbers here are computed in floats; nothing is proven.

## 1. The measurement

**Selection rule**, in this order: (1) CH4/O2/inert only; (2) mole fractions tabulated by the authors, at fixed p and residence time; (3) the authors
state the uncertainty of the mole fractions, of T, of τ and of p; (4) not an optimisation target of GRI-Mech 3.0; (5) within the source, the
series without reported oscillations, and in it the temperature with all species tabulated, the largest conversion, and a carbon sum within 5 % of the inlet.

**Chosen: Song et al. 2019 [1], neat CH4, main point φ = 2 at 1175 K.** The only source we could read that passes (1) to (3). All 17 rows (three
series, 650–1200 K) are computed. 70 values are in `experiments/jsr1/measured.csv`, copied by `extract.py` from the authors' spreadsheet (supplement SM2, sheet "Neat CH4").

| | Stated in [1] (article p. 668–669; SM1 p. 5–6) |
|---|---|
| Inlet | 1 % CH4 with 4, 2 or 1 % O2 (φ = 0.5, 1, 2), rest Ar; flow controllers ±0.05 %, gases 99.99 % |
| p | 107 kPa ± 0.2 kPa in the article; 800 Torr = 106.7 kPa in SM1 and SM2 |
| τ | 1.5 s ± 0.1 s. Definition: **not stated** |
| T | ±5 K, type K thermocouple in a glass finger at the centre. Uniformity: "homogeneity in composition and temperature", no number |
| Mole fractions | ±5 % by gas chromatography (CH4, CO, CO2, C2), limit about 10 ppm; ±10–15 % by laser absorption (H2O, CH2O) |
| Meaning of the ± | **not stated** (bound, one or two standard deviations) |
| Reactor | fused silica sphere, about 85 cm³, heated annular preheater with 1 % of the residence time |
| Carbon balance | "below 5 %" deviation; for neat CH4 no numbers, so we summed the table ourselves |
| Oscillations | seen for φ = 0.5 above 1050 K and for φ = 1 above 1100 K; those points are left out by the authors. None reported for φ = 2 |
| Not tabulated for neat CH4 | O2, H2, C2H2 |

| Other source | Mixture and conditions | Rule |
|---|---|---|
| Bahrini 2012 [2] | 6.3 % CH4, 6.3 % O2, He; 106.6 kPa; 1 s; 500–1300 K | fails (2): figures, single numbers in the text; uncertainties not found in the part we read |
| Zhang 2018 [3], its mixture without heptane | 1 % CH4, 4 % O2, 2 % Ar, N2; 1 atm; 1000–1200 K; mole fractions 5 % | fails (2) in the part we read: figures, and τ varies with T (defined at reactor T); uncertainty of T not found |
| Wang 2021 [4] | 1–5 % CH4, CH4/O2 2–6, N2; 101 kPa; 1–3 s; 973–1273 K | fails (2): figures; supporting information not obtained. **Shows a GRI-Mech 3.0 comparison**: good for CH4 and O2 |
| Arunthanayothin 2021 [5] | CH4 with NH3 in He; 106.7 kPa; 1.5 s; T ±5 K, GC ±5 % | fails (1) |
| Tian 2022 [6] | CH4, φ 0.5 and 1; 12 atm; 875–1050 K; τ 1.25–1.55 s | paywall: tables and uncertainties missing |
| Dagaut 1991 [7]; Le Cong 2008 [8]; Dagaut 2005 [9] | CH4 (with H2O, with NO) in the Orléans reactor | paywall: everything missing |

"Paywall" means that a better set may exist there. ChemKED's `methane/` folder has no reactor set that we recognise by name. The GRI target list
(text30.html, our copy cut off at the end) has one reactor entry, an unpublished one from 1995; [1] is 20 years younger than the mechanism.

**Doubts, noted before computing.**
- φ = 2, 1200 K, the only point with large conversion: the tabulated species hold **0.515 % carbon against 1 % at the inlet**. Either C2H2 is missing,
  or a value is wrong. (With NO2 added, the same table has CO = 5.4e-3 at 1200 K; here it is 6.2e-4.) So its CO is not usable. We keep the row and flag it.
- Elsewhere the carbon sum is 1.005–1.051 %, on average about 2 % too high, and unreacted CH4 reads up to 1.048 %. The conversion at the other points
  is at most 8 %, so CH4 itself, known to 5 %, says little there. The products must carry the test.
- φ = 1, 1000 K has 29 ppm CO2 but no CO, and φ = 0.5, 975 K has 6.8 ppm CO, below the stated limit.

**Published predictions we have seen.** None of GRI-Mech 3.0 for [1]. SM1 Fig. S21 compares CH4 at φ = 1 with four other models: at 1100 K they give
about 0.6e-3, 2.5e-3, 4.2e-3 and 9.1e-3, measured 9.2e-3. So models disagree wildly here, and SM1 Figs. S7, S8 show one of them steady at 1100 K and oscillating at 1200 K.

## 2. The claim and the rule (fixed before the first simulation)

**Model.** GRI-Mech 3.0 as printed, ideal gas, perfectly stirred, isothermal, fixed T, p, τ; no wall chemistry, no sampling effects, inlet pure CH4/O2/Ar. C = p/(RT) is the
total concentration, c_k⁰ = C x_k⁰ the inlet composition at reactor T and p, ω_k(T, c) the production rate, V the volume, Q_in and Q_out the volume flows, both at reactor T and p.
Species balance: Q_in c_k⁰ − Q_out c_k + V ω_k = 0. Its sum over k gives Q_out = Q_in + V Σω/C exactly. [1] does not define τ. We read **τ = V/Q_in**:

  F_k(c) = (c_k⁰ − c_k)/τ + ω_k(T, c) − (c_k/C) Σ_j ω_j(T, c) = 0,  c_k ≥ 0,  Σ c_k = C.

The other reading, τ = V/Q_out, replaces c_k/C in the last term by c_k⁰/C. The same F is dc/dt of the reactor at constant p and T, so the eigenvalues of ∂F/∂c decide stability.

**Window.** For species s with measured y and stated relative error w: W = [y(1 − w), y(1 + w)], w = 0.05 (GC), 0.15 (H2O, CH2O). Box B: T ± 5 K, τ ± 0.1 s, p ± 0.2 kPa
around 1175 K, 1.5 s, 107 kPa, each inlet flow ± 0.05 %. **All ± are read as bounds here**; the source does not say what they are.

- **(N) nominal:** the steady state reached from fresh gas at the nominal point has x_s ∈ W.
- **(E) for some:** there is a point of B, and a steady state there, with x_s ∈ W.
- **(R) for none:** no steady state at any point of B has x_s ∈ W. This is the negation of (E).

(N) names its steady state by the start; a proof of an algebraic root gives "there is a steady state with …", which is weaker, and (R) needs all roots. We would notice several states or
oscillation by: different ends from fresh and from burnt gas (equilibrium at T, p); an integration that does not settle within 1000 τ; an eigenvalue of ∂F/∂c with positive real part. This can miss states that neither start reaches.

**Quantities, all in ln x_s, as half ranges.** *E* = sum of the effects of the four parts of B, each found by recomputing at both ends. *K* = root of the sum of squares of the effects of the ten most
influential reactions for s, each k multiplied and divided by f; f = 10^(Δ log k) from Baulch 2005 [10] where it lists the reaction, otherwise 1.5 (judgement).
*O* = sum of: the other reading of τ; 106.7 for 107 kPa; a further 5 K for temperature differences inside the reactor (judgement, no number stated); 2 % for the carbon sum.
*d* = ln(model/measured), and margin *m* = | |d| − w |.

**Go for species s at the main point only if all hold:**
1. **Not empty (the trap):** K ≥ 2 (E + w).
2. **Decided:** m > E + O. Then no point of B and no listed omission changes in or out, as far as single changes add up.
3. **Same outcome** with every ± read as one standard deviation and doubled (w, T, τ, p, inlet), and with the other reading of τ.
4. **Clean:** both starts end in the same stable steady state, at the nominal point and at the ends of B; y ≥ 30 ppm (three times the stated limit).
5. **Cost:** at most 20 CPU hours [estimate], from the T interval that a Krawczyk step accepts in floats.

Seven species are tried, so one passing by luck is possible: a go for one species only, with K/(E + w) below 3, is called weak. The other 16 rows are shown and decide nothing.

**Expected, from the measured values alone** (1150 to 1175 K, φ = 2):

| | CO | C2H4 | C2H6 | CO2 | CH2O | CH4 |
|---|---|---|---|---|---|---|
| d ln x/d ln T, measured | 57 | 54 | 30 | 23 | 3.7 | −3.4 |
| effect of ±5 K | 24 % | 23 % | 13 % | 10 % | 1.6 % | 1.5 % |

So CO, C2H4 and probably CO2 fail 1 or 2 unless the model is far off. CH4 should fail 1, since little of it reacts. CH2O and C2H6 are the hope: CH2O hardly
depends on T, but it is made and destroyed fast, so its level should follow rate constants (guess). Near 1200 K the measured CH4 falls by 78 % in 25 K; if the model has that step below 1180 K, everything at the main point fails.

## 3. What the floats say

`experiments/jsr1/jsr.py`: Cantera to the steady state from fresh and from burnt gas, then the residual and a Newton step with our own code for F. The two agree to 6e-6 (relative) or better, mostly
1e-9. Both starts agree in all rows but four: φ = 1 at 1075 and 1100 K never settles (oscillation; the authors report it only above 1100 K), φ = 2 at 1125 and 1150 K has two stable states.

**Main point, φ = 2, 1175 K** (all in ln x; w measured, the rest computed; rule 5 is met for enclosing one root [estimate]):

| | measured | model | d | w | E | K | O | rule 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| CH4 | 9.27e-3 | 3.23e-3 | −1.05 | 0.05 | 1.07 | 0.91 | 0.56 | no | no | no | no |
| CO | 1.87e-4 | 4.68e-3 | +3.22 | 0.05 | 2.71 | 2.50 | 1.40 | no | no | no | no |
| CO2 | 3.59e-5 | 9.33e-4 | +3.26 | 0.05 | 4.54 | 4.56 | 2.33 | no | no | no | no |
| C2H4 | 1.50e-4 | 3.53e-4 | +0.86 | 0.05 | 1.35 | 1.90 | 0.73 | no | no | no | no |
| C2H6 | 1.43e-4 | 8.95e-5 | −0.47 | 0.05 | 0.23 | 0.63 | 0.12 | yes | yes | yes | **no** |
| H2O | 1.27e-3 | 8.13e-3 | +1.86 | 0.15 | 2.48 | 3.08 | 1.28 | no | no | no | no |
| CH2O | 5.20e-5 | 1.59e-5 | −1.18 | 0.15 | 1.20 | 1.29 | 0.62 | no | no | no | no |

Rule 4 fails for all: at 1170 K, or at τ = 1.4 s, fresh gas stays at x(CH4) = 0.0092 and burnt gas at 0.0033. (N) is false for all seven. (E) holds in floats for CH4 and CH2O, near 1170 K on the
stable, almost unreacted branch. C2H4, C2H6 and H2O reach their windows only on the unstable middle branch, CO and CO2 nowhere that we found.
C2H6 passes 1 to 3 partly by accident: it is not monotone across the ignition, so the ends of B understate E.

- **The other rows** decide nothing. Below the ignition the products have d ln x/d ln T of +20 to +94 and K/(E + w) of about 2.5 to 4.5; the model is mostly low there, often by factors 1.5 to 7, in single rows far more. CH4 there is the trap itself
(E and K both below 0.05). If the model stayed burnt over all of B, linear slopes at 1175 K would give K/(E + w) = 6.0 for C2H6, 5.6 for C2H4, 4.3 for CH4: away from the ignition a burnt gas is a fair test.
- **Badly chosen.** (a) The largest-conversion criterion pulls the choice towards the ignition; §2 named that risk. (b) Half ranges from the ends of B misjudge what is not monotone. (c) The ten
reactions were picked by slopes on the burnt branch, which miss some that move the ignition (CH3 + O2). We did not change the rule.
- **Ignition temperature** (not in the rule, seen afterwards). Model 1171 K for φ = 2, moved ±9.6 K by B and ±45 K by the rate constants (linear). Measured: a step between 1175 and 1200 K, so the two agree
within about the error. Largest slopes dT/d ln k in K: H + O2 → O + OH −41, 2 CH3 (+M) +35, CH3 + O2 → OH + CH2O −22, H + CH4 +17.

**φ = 0.5, 1025 K** (picked after seeing results, so it is no go). Model ignition 992 ± 9 K, 33 K below the measured point; both starts end burnt at the ends of B. Same arithmetic:

| | measured | model | d | w | E | K | O |
|---|---|---|---|---|---|---|---|
| CH4 | 9.61e-3 | 2.15e-4 | −3.80 | 0.05 | 0.15 | 2.56 | 0.12 |
| CO | 1.93e-4 | 1.28e-3 | +1.89 | 0.05 | 0.12 | 2.21 | 0.10 |
| H2O | 1.14e-3 | 1.94e-2 | +2.84 | 0.15 | 0.005 | 2.78 | 0.02 |

These three and C2H6 would pass rules 1 to 4. **What it would and would not say:** K comes mainly from HO2 + CH3 → OH + CH3O, which [10] knows to a factor 10. With that one constant divided by
ten the model stays unreacted (CH4 0.0099). So a mismatch would speak against GRI-Mech 3.0 as printed, not against its reactions within their uncertainty. Radical loss on the silica wall would act in the same direction and is not in the model.
H2O is the weakest of the three: on the burnt branch it only says that the methane is gone (linear K 0.05, less than w).

**What a proof would need** [estimates, first order, floats]. 35 unknowns (no nitrogen). Condition number of ∂F/∂c in relative scaling: 635 at φ = 2, 1175 K (unscaled 2.4e9), 561 at 1200 K, 155 at φ = 0.5, 1025 K.
One Krawczyk step accepts T ± 3.6 K, at least ± 5.0 K and ± 4.7 K there, and with T, τ and p together 0.44, 0.61 and 0.60 of B.
About 27 boxes would cover B around one root away from an ignition: minutes. No such cover exists for φ = 2, 1175 K, where the root ends inside B. The claim worth having, (R), needs
the exclusion of every other root in 35 dimensions. We have no method priced for that; it is the real cost.
- **Doubts.** The meaning of ± and the definition of τ are not stated in [1]. K depends on limits we partly set ourselves (1.5 where [10] has none) and on treating them as independent. Two starts can miss steady states.
1025 K is near the lower end of what GRI-Mech 3.0 was made for (from memory, not checked).
- **Next, if at all:** fix a claim (R) for CH4 or CO at φ = 0.5, 1025 K before more computing, first settling whether excluding all other roots is affordable. Chosen on known data, it would be a demonstration, not a blind test.

## Sources (accessed 2026-12-29)

1. Y. Song, L. Marrodán, N. Vin, O. Herbinet, E. Assaf, C. Fittschen, A. Stagni, T. Faravelli, M. U. Alzueta, F. Battin-Leclerc, Proc. Combust. Inst. 37 (2019) 667–675, doi 10.1016/j.proci.2018.06.115. Open, CC BY 4.0. SM1, SM2: links and hashes in `data/inputs.toml`.
2. Bahrini et al., Chem. Phys. Lett. 534 (2012) 1–7, doi 10.1016/j.cplett.2012.03.012, PMC3662210.
3. Zhang et al., Energy Fuels 32 (2018) 11970–11978, doi 10.1021/acs.energyfuels.8b03124.
4. Wang et al., ACS Omega 6 (2021) 33757–33768, doi 10.1021/acsomega.1c05020, PMC8674986.
5. Arunthanayothin et al., Proc. Combust. Inst. 38 (2021) 345–353, doi 10.1016/j.proci.2020.07.061, hal-03196454.
6. Tian et al., Combust. Flame 245 (2022) 112377, doi 10.1016/j.combustflame.2022.112377. Not read.
7. Dagaut, Boettner, Cathonnet, Combust. Sci. Technol. 77 (1991), doi 10.1080/00102209108951723. Not read.
8. Le Cong, Dagaut, Combust. Sci. Technol. (2008), doi 10.1080/00102200802265929. Not read.
9. Dagaut, Nicolle, Combust. Flame 140 (2005) 161–171. Not read.
10. Baulch et al., J. Phys. Chem. Ref. Data 34 (2005) 757–1397, doi 10.1063/1.1748524, open at srd.nist.gov/jpcrdreprint/1.1748524.pdf.
