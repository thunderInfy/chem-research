# Prior art: what existing tools check in a reaction mechanism

Searched and read on 2026-12-27. "None found" below means none in the sources and searches listed here. It does not
mean nobody has done it. The two closest papers on collision limits (Chen et al. 2017, Yalamanchi et al. 2020) are
paywalled and we have not read them.

## Answers

**One of the four is already done in part: (d).** A public project, FormalChemLab, issues chemistry certificates with
exact rational numbers and Lean proofs. We cannot claim that re-checkable certificates for kinetics are new in general.
We found none for the checks we plan (continuity at Tmid, cp > 0, collision limits, explicit reverse rates) on a
published mechanism.

| Question | Answer | Evidence |
|---|---|---|
| (a) Continuity at Tmid tested against the rounding of the printed coefficients, or with interval arithmetic | **No**, none found | Where we could see the test, it compares floats with a fixed tolerance: Cantera 0.01 and 0.001 (relative), ChemCheck 0.1 (absolute), LLNL 0.1, Arrhenius.jl 1e-6 (relative), SDToolbox 1e-5 (absolute). Ansys lets the user set it. OpenSMOKE++ states none in the part we read. KAUST tool: could not determine. |
| (b) cp > 0, or a reverse rate below the collision limit, established over a whole T (and P) range | **No**, none found | Collision checks use sample points: one user-chosen (T, P) in ChemCheck, a list of temperatures in the LLNL checker. RMG tests only the ends of the range and assumes the rate is monotonic between them. We saw no cp > 0 check in any tool. Arrhenius.jl samples every 300 K, forward only. KAUST tool, Ansys and Chen et al.: could not determine. Related: FormalChemLab proves a bound over a whole T interval for a plain Arrhenius rate (A > 0, E > 0). |
| (c) Detailed balance or Wegscheider cycles checked for explicit reverse rates | **No**, none found on a published mechanism's own reverse rates | FormalChemLab closes cycles exactly on 18 H2/O2 reactions, but all are forward-only, so closure holds by definition and its violations are synthetic. Symbolic conditions have been derived for a syngas mechanism (arXiv 1304.7964), without a test of its rates in the part we read. Theory: Gorban & Yablonsky (arXiv 1101.5280). |
| (d) A result that a separate program can re-check | **Yes, in part** | FormalChemLab: JSON certificates with exact numerator/denominator pairs, some proved in Lean. Its report counts 20 of 1,676 certificates as Lean-verified. Every other tool here gives plots, logs, tables or warnings. |

What this leaves open, as far as we can tell: a continuity test whose tolerance comes from the printed digits; cp > 0
and collision-limit verdicts that hold over the whole range; and detailed balance on the REV rates of real mechanisms,
such as the LLNL ones. Before claiming (b) as new, someone should get the full text of Yalamanchi et al. (2020) and
Chen et al. (2017).

## Tools

### Cantera (loader and `ck2yaml`)

*Source code read in part, main at `36c3f5f`. BSD-3-Clause. https://github.com/Cantera/cantera*

- **Thermo:** `NasaPoly2::validate` compares the two polynomials at Tmid only, in double precision, and warns if
  - |Δcp/R| / (|cp/R| + 1e-4) > 0.01,
  - |Δh/RT| / (cp/R) > 0.001,
  - |Δs/R| / (|s/R| + cp/R) > 0.001,

  with the low-range values in the denominators. The authors fixed these numbers. There is no cp > 0 check in that file.
- **Reactions:** elemental balance to 1e-4 relative; undeclared duplicates; an undeclared negative A is an error. PLOG
  rates must be positive at each listed pressure at six temperatures (300, 500, 1000, 2000, 5000 and 10000 K).
- **REV:** `ck2yaml` turns a reaction with REV into two irreversible reactions and drops the reverse if its A is 0. It
  does not compare the pair with the equilibrium constant. After conversion, nothing marks the two as a pair.
- We saw no collision-limit check in the files we read; we did not search the whole code base.

### ChemCheck

*Paper read in full: Xu & West, 12th US National Combustion Meeting, 2021 (NSF PAR 10259944, 10 pp.). `chemcheck.py`
read in full, repository tree `d6805ef`. Licence file: BSD-3-Clause text. A web app built on Cantera.*

- **Thermo:** passes if |Δcp/R|, |Δh/RT| and |Δs/R| at Tmid are each at most 0.1. This tolerance is in the code; the
  paper does not give one (§2.2). Floats. Failures are plotted.
- **Negative rates:** PLOG and duplicate sums at "7 temperature points from 200 K to 10000 K" (§2.3, p. 5).
- **Collision limit:** "at a user-specified pressure and temperature" (§2.4, p. 6), for two reactants, and for two
  products when the reaction is reversible, with the reverse rate taken from the equilibrium constant.
- **Found:** "tested on over 50 published models" (p. 2); syntax errors in 15 (Table 1); a discontinuity in H2CNO in a
  2009 model (Fig. 2); six reactions of NOMecha2.0 (Lamoureux et al. 2016) above the limit at 300 K and 1 atm (p. 6).
- No cp > 0 check and no detailed balance.

### LLNL mechanism checker

*Paper read in full as the open preprint: Killingsworth, McNenly, Whitesides & Wagnon (2020), Combust. Flame
221:170-179, doi 10.1016/j.combustflame.2020.06.010. OSTI 1771432, "Cloud based tool for analysis of chemical kinetic
mechanisms", is this same paper. Page numbers are the
[preprint's](https://combustiontools.llnl.gov/static/MechCheck_CandF_2020_08_02.pdf). The web tool needs registration, so
we did not use it. We found no public source code or licence.*

- **Thermo (§2.1):** jump at Tmid, non-dimensional, against 0.1, which the authors chose because it "is typically large
  enough to impact the solver" (p. 2). Can refit the coefficients by least squares to remove the jump (§2.2).
- **Rates (§3.2):** unimolecular rates against kB·T/h and bimolecular rates against a hard-sphere limit, "for all the
  temperatures tested", by default 300-3000 K and 6 MPa. Ratios above 1 are called "suspect" (pp. 6-7).
- **Also:** more than three reactants, species with no source or sink, outliers among isomers, and large Jacobian terms
  along one ignition run.
- **Found:** 13 of 14 thermo files from the models surveyed by Chen et al. had a jump above 0.1 in at least one species,
  frequently tens to hundreds (p. 2). In a biodiesel surrogate (3,299 species), third-order terms above 1e20 s^-1 often came
  from reverse rates computed from equilibrium (pp. 8, 11).
- No exact or interval arithmetic, no cp > 0 check, and no comparison of REV with equilibrium in the paper.

### KAUST CloudFlame tool

*Abstract only: Yalamanchi, Tingas, Im & Sarathy (2020), Int. J. Chem. Kinet. 52:599-610, doi 10.1002/kin.21373. The two
open copies we found listed did not load (KAUST repository: HTTP 403; Napier: connection refused).*

- Screens bimolecular reactions against the collision limit, for pressure-independent, falloff and PLOG rates, and
  has a timescale analysis.
- Applied to three AramcoMech versions and to biodiesel, tetrahydropyran and gasoline surrogates.
- **Could not determine:** which temperatures and tolerances, how the reverse rate is formed, and what was found.

### Ansys Chemkin Mechanism Inspector

*Documentation only: Chemkin Reaction Workbench User's Manual, §2.1.4, 2026 R1. Proprietary.*

- Lists thermo discontinuities, and forward and reverse rates above a threshold "for the specified range of
  temperatures". Both limits are set by the user; we did not find the defaults. The manual does not say how the range is
  covered.
- The rate threshold depends on molecularity. The manual does not mention a limit for each collision pair.
- Also flags activation energies below the reaction enthalpy, and zero or negative A factors, including in REV lines.
- No comparison of REV with equilibrium is mentioned. Exports `.csv`.

### Arrhenius.jl

*Source code read: `GasMechanismAudit.jl` in full at `f419c1f`, plus the documentation. MIT.*

- **Thermo:** relative jump at the first Tmid against 1e-6, Float64.
- **Rates:** elemental balance to 1e-10; undeclared negative A; sign of PLOG sums at six temperatures and the ends of the
  range (BigFloat is used here to avoid cancellation, without error bounds).
- **Collision limit:** forward rate only, every 300 K from 300 to 3000 K, flagged only above 100 times the limit. The
  code calls it heuristic.
- No reverse check, no cp > 0 check, no detailed balance. A script audits seven ammonia mechanisms; we have not seen its
  output.

### RMG-Py

*Source code read in part (`rmgpy/reaction.py`, `rmgpy/rmg/main.py`) at `032e9d2`. MIT.*

- `check_collision_limit_violation` compares forward and equilibrium-derived reverse rates with the collision limit at
  Tmin and Tmax, and at the corners of the (T, P) range if the rate depends on pressure. Its docstring says "Assuming a
  monotonic behaviour of the kinetics".
- The monotonic assumption matters. A reverse rate is k_f/K_c, and both parts bend with temperature, so a maximum inside
  the range is possible and this test would miss it. That is our reasoning; we have not measured how often it happens.
- Any ratio above 1 goes to `collision_rate_violators.log`. Floats.

### FormalChemLab

*README, Module 3 report and one Lean file read; other files searched by keyword only. Commit `fd549c0`. Apache-2.0.
Describes itself as feasibility prototypes.*

This is the closest work to ours. We have not run it or its proofs.

- **Cycles:** exact-rational Hess and Wegscheider closure on a closed H2/O2 subnetwork from the RMG database (8 species,
  18 reactions, 12 independent cycles), with 6 of 10 certificates checked by the Lean kernel. The report says that all 18
  entries are "forward-only" and that closure is therefore "strictly definitional". It works at 298.15 K and 1000 K.
- **Rates:** Lean theorems (`rat_arrhenius_log_enclosure`, `rat_arrhenius_range`) bound k(T) = A exp(-E/RT) over a
  temperature interval, for A > 0 and E > 0. There is no T^n factor, reverse rate or collision limit.
- **Certificates:** JSON with exact rationals; 20 of 1,676 Lean-verified, the rest marked `not_run`.
- **Thermo:** NASA-7 values are rounded to 1e-9. We saw no continuity or cp > 0 check.

### SDToolbox `thermo_check.py`

*Source code read in part (Caltech, September 2018 version). Licence not checked.*

Checks jumps and slope jumps of cp, h and s at Tmid against an absolute 1e-5, which the user can change. Floats. Writes
the failing species to a file; a companion script refits them.

### OpenSMOKE++ kinetic pre-processor

*Paper read in part: Cuoci et al. (2015), open copy from Politecnico di Milano, §4.1. Source code not read.*

"Checks the consistency of thermodynamic coefficients" at the common temperature, with no tolerance stated in the part
we read, and can adjust them to be continuous through the third derivative. Also checks stoichiometry and duplicates.
Accepts explicit reverse rates; we found no detailed-balance test.

## Papers without a tool

| Source | Read | What matters here |
|---|---|---|
| Chen, Wang & Wang (2017), "Violation of collision limit in recently published reaction models", Combust. Flame 186:208-210 | Not read: no open version found | Second-hand, from Xu & West (2021), p. 1: 15 of 20 models had rates over the limit, by up to 73 orders of magnitude. Killingsworth et al. (2020) say it used "a number of temperatures". We could not get the list of models. |
| "Correction of reaction models using collision limit violation analyses: Application to a silane reaction model" (2020), Combust. Flame 217:346-359 | Search snippet only: no open version found | 13 rates over the limit; 30 thermo data sets corrected. Method could not be determined. |
| "Structural analysis of combustion mechanisms" (arXiv 1304.7964) | In part | 39 H2, CO and methanol mechanisms. Derives symbolic detailed-balance conditions for a mechanism of the Kéromnès et al. (2013) type (pp. 11-12). We saw no test of the actual rates. |
| Gorban & Yablonsky, "Extended detailed balance for systems with irreversible reactions" (arXiv 1101.5280) | Abstract, rest skimmed | The conditions that apply when some steps are one-way. Useful for our own check; no published mechanism tested in what we saw. |
| Sirumalla et al. (arXiv 1708.02232) | In part | Mentions rates several orders of magnitude over the collision limit, citing Chen et al. |
| "Tight, efficient bounds on the solutions of chemical kinetics models" | Abstract only | Interval bounds on the solutions of the rate equations under uncertain parameters. Not a check of the mechanism. |
| JCZS2i thermo database report (OSTI 1096480) | Search snippet only | The authors met negative cp at high temperature and checked their extrapolations by plotting to 20,000 K. |
| `irrev_mech` (github.com/kyleniemeyer/mech_util) | Search snippet only | Fits reverse Arrhenius rates to make a mechanism irreversible. A converter, not a checker. |

## What we could not get

- Full text of Chen et al. (2017), Yalamanchi et al. (2020) and the silane paper (2020).
- The LLNL and KAUST web tools in use. The LLNL one needs an account, and we do not sign up for sites.
- The default tolerances of the Ansys inspector.
- USC Mech II: the official links answer HTTP 400. It is in `data/mechanisms.toml` without hashes or counts.

We found no open text that names a collision-limit violation in any version listed in `data/mechanisms.toml`, so no
entry there claims one.

## Queries run

Web search, 2026-12-27:

1. `"Violation of collision limit in recently published reaction models" Combustion and Flame 2017 pdf open access`
2. `Yalamanchi 2020 online tool collision limit violation timescale kinetic mechanism Int. J. Chem. Kinet. 10.1002/kin.21373`
3. `"Cloud based tool for analysis of chemical kinetic mechanisms" OSTI 1771432`
4. `ChemCheck Cantera chemical kinetics diagnostic tool github negative rate thermodynamic discontinuity collision limit`
5. `LLNL "Mech Checker" combustiontools.llnl.gov mechanism thermodynamic check transport`
6. `Ansys Chemkin "Mechanism Inspector" collision limit thermodynamic discontinuity reverse rate check`
7. `silane combustion mechanism collision limit violation corrected 2020 Combustion and Flame model analysis`
8. `detailed balance Wegscheider conditions check combustion mechanism irreversible reactions explicit reverse rate thermodynamic consistency tool`
9. `interval arithmetic verified chemical kinetics mechanism rate constants NASA polynomial guaranteed bounds`
10. `Chen Wang Wang "collision limit" reaction models 2017 "73 orders of magnitude" OR "Lennard-Jones" reverse rate coefficient check method temperatures author manuscript OSTI`
11. `thermodynamic consistency kinetic mechanism combustion "detailed balance" violation explicit reverse rate REV mechanism reversible vs irreversible equilibrium error checked mechanisms`
12. `formal verification reaction mechanism certificate detailed balance exact rational arithmetic chemical kinetics proof Lean OR Coq OR "interval arithmetic" combustion`
13. `NASA polynomial discontinuity common temperature Tmid mechanism species survey refit continuity heat capacity negative cp check combustion thermo database`
14. `thermodynamic consistency of hydrogen syngas mechanism explicit reverse rate parameters versus equilibrium constant inconsistency REV CHEMKIN mechanism comparison`
15. `check forward and reverse rate coefficients consistent with thermochemistry mechanism "irreversible" reactions "detailed balancing" violation combustion mechanism "entropy" error ammonia OR methane OR n-heptane`
16. `NASA polynomial heat capacity positivity check negative cp entire temperature range thermochemical database consistency tool ThermoML OR ATcT OR Burcat polynomial errors detection`
17. `OpenSMOKE++ kinetic preprocessor thermodynamics consistency check polynomial coefficients discontinuity cp intermediate temperature reaction reverse rate check report`
18. `github CHEMKIN mechanism checker thermo discontinuity collision rate limit reverse rate tool python "mechanism" validation "collision limit"`

Not searched: non-English literature, theses, and biochemical network tools beyond one search hit. Thermodynamic
consistency is a developed subject in biochemistry, so (c) and (d) may have precedents there.
