# Methane in a jet-stirred reactor, to test GRI-Mech 3.0 against: scoping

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
