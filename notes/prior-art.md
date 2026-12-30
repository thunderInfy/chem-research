# Prior art: what existing tools check in a reaction mechanism

Searched and read on 2026-12-27. "None found" below means none in the sources and searches listed here. It does not
mean nobody has done it. The two closest papers on collision limits (Chen et al. 2017, Yalamanchi et al. 2020) were read
in full on 2026-12-28, and so were the lists in the Supporting Information of the second.

A second search the same day covered thermodynamic consistency in biochemistry, surface catalysis, ion channels and
atmospheric chemistry. It changed the answer to (c). A third search, on 2026-12-30, was about
[counting the fewest entries that are off](#the-fewest-entries-to-leave-out).

## Answers

**One of the four is already done in part: (d).** A public project, FormalChemLab, issues chemistry certificates with
exact rational numbers and Lean proofs. We cannot claim that re-checkable certificates for kinetics are new in general.
We found none for the checks we plan (continuity at Tmid, cp > 0, collision limits, explicit reverse rates) on a
published mechanism.

**Outside combustion, (c) has been done too.** Biochemists have tested published models against the cycle conditions,
found failures, and computed the smallest least-squares change to the rate constants that repairs them (Jenkinson &
Goutsias 2011). Catalysis has a tool that computes minimal corrections (DETCHEM ADJUST). We cannot claim the check, the
cycle conditions or the idea of a smallest correction as new. See
[Thermodynamic consistency outside combustion](#thermodynamic-consistency-outside-combustion).

| Question | Answer | Evidence |
|---|---|---|
| (a) Continuity at Tmid tested against the rounding of the printed coefficients, or with interval arithmetic | **No**, none found | Where we could see the test, it compares floats with a fixed tolerance: Cantera 0.01 and 0.001 (relative), ChemCheck 0.1 (absolute), LLNL 0.1, Arrhenius.jl 1e-6 (relative), SDToolbox 1e-5 (absolute). Ansys lets the user set it. OpenSMOKE++ states none in the part we read. The paper on the KAUST tool describes no such test. |
| (b) cp > 0, or a reverse rate below the collision limit, established over a whole T (and P) range | **No**, none found with a guarantee. Screening over a range has been done | Chen et al. (2017) take the maximum over a temperature range; they do not say how they find it and claim no guarantee. The KAUST tool tests every 50 K from 300 to 2000 K, and PLOG at each printed pressure. Other collision checks use sample points: one user-chosen (T, P) in ChemCheck, a list of temperatures in the LLNL checker. RMG tests only the ends of the range and assumes the rate is monotonic between them. We saw no cp > 0 check in any tool. Arrhenius.jl samples every 300 K, forward only. Ansys: could not determine. Related: FormalChemLab proves a bound over a whole T interval for a plain Arrhenius rate (A > 0, E > 0). |
| (c) Detailed balance or Wegscheider cycles checked for explicit reverse rates | **Yes in biochemistry, in part in catalysis. None found** on the REV rates of a published combustion mechanism | A published EGF signalling model meets 10 of its 18 cycle conditions (Jenkinson & Goutsias 2011). In combustion, Schmitz (2000) derives a cycle relation for a published ethanol mechanism but does not test its rates. FormalChemLab closes cycles exactly on 18 H2/O2 reactions, but all are forward-only, so closure holds by definition and its violations are synthetic. Symbolic conditions have been derived for a syngas mechanism (arXiv 1304.7964), without a test of its rates in the part we read. Theory: Gorban & Yablonsky (arXiv 1101.5280). |
| (d) A result that a separate program can re-check | **Yes, in part** | FormalChemLab: JSON certificates with exact numerator/denominator pairs, some proved in Lean. Its report counts 20 of 1,676 certificates as Lean-verified. Every other tool here gives plots, logs, tables or warnings. The second search found no certificate or interval arithmetic for detailed balance on given rate constants. |

What this leaves open, as far as we can tell: a continuity test whose tolerance comes from the printed digits; cp > 0
and collision-limit verdicts that hold over the whole range; and, for (c), the narrower points under
[What can still be new](#what-can-still-be-new). For (b), screening over a temperature range
as a goal is that of Chen et al. (2017) and Yalamanchi et al. (2020) before us. What we add is the guarantee for the whole
range and the separately checked certificate. Before claiming the size of a violation as new, someone should get
Tischer & Deutschmann (2026) and Mhadeshwar et al. (2003).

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

*Paper and [code](https://github.com/kiranyalamanchi/CLC_script) (Apache-2.0) read: Yalamanchi, Tingas, Im & Sarathy (2020),
Int. J. Chem. Kinet. 52:599-610, doi 10.1002/kin.21373, and the violation lists in its Supporting Information. Not read:
Yalamanchi's thesis (KAUST 2022, doi 10.25781/KAUST-D3679), whose download failed.*

- Screens bimolecular reactions against the collision limit, for pressure-independent, falloff and PLOG rates, and
  has a timescale analysis.
- 300-2000 K in steps of 50 K (p. 603). Falloff rates in the high-pressure limit only, PLOG at each pressure of the file.
  Reverse rates are kf/Kc (p. 601). The code compares each reaction by itself and has no factor 1/2 for A + A.
- AramcoMech 1.3, 2.0 and 3.0 and FFCM-1 each have one or more rates above the limit (p. 603). Table 1 names 11 directions
  in AramcoMech 1.3, and pp. 603-604 discuss them. The Supporting Information lists 51 directions in 2.0, 63 in
  3.0 and 4 in FFCM-1. It has the modified 1.3 files, but no list for 1.3. The paper also announces timescale results for
  other fuels there; the archive we have holds none.
- By their account, some of these rates in 1.3 were corrected in 2.0 and 3.0, and some newly added reactions in recent
  models exceed the limit.
- Lumped reactions (p. 602): the total of a lumped reaction should stay below the sum of the elementary reactions with the
  same reactants, and that sum is bounded by the collision limit. So a lumped reaction above the limit needs another look.
  No sum over the listed reactions of a pair is described or coded.
- Also applied to biodiesel, tetrahydropyran and gasoline surrogates.
- [survey.md](survey.md#which-of-these-were-known) compares Table 1 with AramcoMech 3.0, and their printed lists for 3.0 and
  FFCM-1 with our findings and with their method as we implemented it.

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
| Chen, Wang & Wang (2017), "Violation of collision limit in recently published reaction models", Combust. Flame 186:208-210 | In full, and the text of its supplement | 15 of 20 models from consecutive journal issues had rates considerably over the limit, by up to 73 orders of magnitude. Bimolecular directions, the high-pressure limit only, reverse from Kc unless printed. The measure is the largest k/k_lim over a range (their Eq. 4), up to 2500 K from 300, 500 or 1000 K; how the maximum is found is not said. The models are anonymous and in random order, and no reaction is named, in the supplement neither. As causes they give a mismatch of kf and thermo data, which usually grows towards low T, extrapolation and misprints. |
| "Correction of reaction models using collision limit violation analyses: Application to a silane reaction model" (2020), Combust. Flame 217:346-359 | Search snippet only: no open version found | 13 rates over the limit; 30 thermo data sets corrected. Method could not be determined. |
| "Structural analysis of combustion mechanisms" (arXiv 1304.7964) | In part | 39 H2, CO and methanol mechanisms. Derives symbolic detailed-balance conditions for a mechanism of the Kéromnès et al. (2013) type (pp. 11-12). We saw no test of the actual rates. |
| Gorban & Yablonsky, "Extended detailed balance for systems with irreversible reactions" (arXiv 1101.5280) | Abstract, rest skimmed | The conditions that apply when some steps are one-way. Useful for our own check; no published mechanism tested in what we saw. |
| Sirumalla et al. (arXiv 1708.02232) | In part | Mentions rates several orders of magnitude over the collision limit, citing Chen et al. |
| "Tight, efficient bounds on the solutions of chemical kinetics models" | Abstract only | Interval bounds on the solutions of the rate equations under uncertain parameters. Not a check of the mechanism. |
| JCZS2i thermo database report (OSTI 1096480) | Search snippet only | The authors met negative cp at high temperature and checked their extrapolations by plotting to 20,000 K. |
| `irrev_mech` (github.com/kyleniemeyer/mech_util) | Search snippet only | Fits reverse Arrhenius rates to make a mechanism irreversible. A converter, not a checker. |

## Thermodynamic consistency outside combustion

The check we plan: at a temperature T, let L_r = ln(kf_r/kr_r) for each reaction r with its own reverse rate. Whatever
the thermo data, the ln Kc_r of the reactions in a cycle must cancel. So the smallest possible worst error, over all
thermo data, equals the largest |sum c_r L_r| / sum |c_r| over cycles c. One cycle is then enough to prove a violation of
a given size.

### Five questions

| Question | Answer | Closest evidence |
|---|---|---|
| 1. Has a thermo-independent smallest violation or correction been published? | **Yes, in the least-squares norm.** None found in the max norm, or with one cycle as proof | Jenkinson et al. (2010) and Jenkinson & Goutsias (2011) project published log rate constants onto the consistent set. DETCHEM ADJUST minimises corrections; its norm is not stated in what we read. We found no paper that reports the size as one number for a model. |
| 2. Has anyone scanned published models for violations? | **Yes, for single models and small sets.** None found for a whole repository | One EGF model fails 8 of 18 conditions (Jenkinson & Goutsias 2011). Two of three EGF models fail (Ederer & Gilles 2007). Mhadeshwar et al. (2003) assess literature mechanisms for three surface systems (abstract only). |
| 3. With exact or interval arithmetic, or a re-checkable certificate? | **None found**, apart from FormalChemLab | Ederer & Gilles computed the cycles of an *E. coli* network "using exact arithmetics", from stoichiometry alone. No rate constants were tested. |
| 4. Do methods that impose consistency make a check unnecessary? | **No**, for models already published with independent constants. Yes, for models built with those methods and not edited later | Ederer & Gilles: the parameters of a model that violates detailed balance "cannot be converted" to their form. |
| 5. Combustion or atmospheric chemistry: given reverse rates compared with equilibrium? | **Yes in part, for exoplanet atmospheres. None found** for the REV lines of a combustion mechanism | Venot et al. (2012) and VULCAN (2017) compare whole networks with equilibrium. |

### Biochemistry

- **Jenkinson & Goutsias (2011)**, BMC Syst. Biol. 5:64. *Read in part; additional files not read.* The closest work to
  our plan. They take the EGF/ERK model of Schoeberl et al. (2002) from BioModels. Its closed part has 93 species, 83
  reversible reactions, rank 65 and so 18 independent cycles. "It turns out that the published Schoeberl model satisfies
  only 10 of these conditions". They then find the parameters "closest, in the least-squares sense" to the published
  logs that meet the 18 conditions and 167 other equalities, as the start of a new fit. They say "many published models
  violate these constraints"; we saw no list or count.
- **Jenkinson et al. (2010)**, BMC Bioinformatics 11:547. *Read in part, by keyword.* Same projection, by linear least
  squares. They call failure of the Wegscheider conditions "a common problem in systems biology".
- **Ederer & Gilles (2007)**, Biophys. J., PMC1861785. *Read in part.* Of three EGF models, Kholodenko's respects detailed
  balance; those of Schoeberl et al. (2002) and Liu et al. are "thermodynamically infeasible". No size is given. Their
  own thermodynamic-kinetic form cannot violate detailed balance.
- **multibind**, PMC10104237. *Preprint read in part. MIT, github.com/Becksteinlab/multibind.* Moves inconsistent rates to
  consistent ones by maximum likelihood, so weighted by the stated errors. The examples are its own models.
- **Haldane checks, one enzyme at a time.** arXiv 2607.02784 (*in part*) compares 21 enzyme records with Keq: 18 agree
  within a factor of two and 3 are flagged. MASSef (PMC11070925, *in part*, §2.11) finds Keq 5.3 against 1.4 for one
  enzyme. Both need a known Keq; neither uses cycles.
- **arXiv 2610.17155** (*in part*) reports log-Wegscheider residuals (eq. 25), on synthetic data only.
- **Methods that impose consistency:** Colquhoun et al. (2004), Biophys. J. 86:3510-3518 (*in part*); Yang et al. (2006),
  Biophys. J. 91:1136-1141 (*abstract and introduction*); Stanford et al. (2013), PLOS ONE 0079195 (*in part*); parameter
  balancing by Liebermeister, Klipp, Lubitz and co-workers (*search results only*); Vlad & Ross (2009),
  doi 10.1002/wsbm.50 (*abstract only*).
- **Ion channels:** arXiv 2608.27252 (*in part*, §3) says reversibility "has not always been enforced" and names one model.
  We found no survey.
- **A caution:** in a reduced or open model a failed condition can stand for an energy source that was left out (see arXiv
  2502.04754, *in part*). The same care is needed with lumped steps in a combustion mechanism.

### Surface catalysis

- **DETCHEM ADJUST.** Finds "minimal correction terms" to forward and reverse rates, of the form a + b ln T + c/T, such
  that thermodynamic functions exist for the surface species. Gas-phase thermo is taken as known.
  - *Herrera Delgado, thesis, KIT 2014, read in part (§2.5, pp. 16-17; §4.1.3; p. 143).* Prints a 12-reaction H2/Ni
    mechanism before and after (Tables 4.1 and 4.2, 373-1273 K). In R7, A goes from 5.000e22 to 3.951e23 and Ea from 97.90
    to 104.35 kJ/mol. No single number is given for the violation. Page 143 says that a later mechanism in the thesis
    (Table 5.2) "is not thermodynamically consistent".
  - *Tischer & Deutschmann (2026), Combust. Theory Model. 30(5), doi 10.1080/13647830.2026.2625145, abstract only,
    paywalled.* Presents the algorithm "in full detail". **We have not seen which norm it uses.** A search summary called
    it weighted least squares; we did not find that wording in any text we opened.
- **Mhadeshwar, Wang & Vlachos (2003)**, J. Phys. Chem. B 107:12721-12733, doi 10.1021/jp034954y. *Abstract only.*
  Assesses the thermodynamic validity of literature mechanisms for ethylene hydrogenation, ammonia synthesis and hydrogen
  oxidation. We have not seen the results.
- **The same group's report**, OSTI 840267. *Read in part, pp. 19-21.* "Most previous work on surface reaction mechanism
  has violated thermodynamic consistency". We saw no list. It tests five cycles of the group's own H2/Pt mechanism against
  gas-phase values, so it needs thermo data.
- **Salciccioli et al. (2011)**, Chem. Eng. Sci., §4.1. *Read in part.* A review. Shows how a cycle error moves the
  equilibrium constant of the water-gas shift: a 2 kcal/mol change to one barrier turns 109,100 into 3,800 at 300 K.

### Combustion, atmospheres and network theory

- **Schmitz (2000)**, "Thermodynamic consistency of reaction mechanisms and null cycles", J. Chem. Phys. 112:10714-10717,
  doi 10.1063/1.481715. *Read in full.* The closest precedent for the argument itself: relations between kf/kr around a
  cycle that hold for any thermo data. One of its examples is the ethanol mechanism of Dagaut, Boettner & Cathonnet
  (1992), for which it derives such a relation without testing the rates. Two others show published conclusions that
  contradict a cycle relation. No size, no norm.
- **Venot et al. (2012)**, arXiv 1208.0560. *Read in part, pp. 4-5.* Keeps separately measured forward and reverse rates
  for CH4 = CH3 + H, C2H6 = 2 CH3 and H2O2 = 2 OH, so their ratio departs from Keq(T). The steady state then differs from
  equilibrium "below 1% for most species, and always below 5%". They also say that in combustion it is common to use
  measured rates in both directions for small species such as CH4, CH3 and OH.
- **VULCAN, Tsai et al. (2017)**, arXiv 1607.00409. *Read in part, §4.* Tried measured reverse rates and found that the
  network "does not always reproduce chemical equilibrium", then computed all reverse rates from thermo. No numbers per
  reaction.
- **Kanwar et al. (2025)**, arXiv 2505.13705. *Read in part, §3.3.* Merges two astrochemical networks (5,539 reactions,
  2,466 pairs), throws away the given endothermic rates and recomputes them. Does not say how far off they were.
- **Theory:** Schuster & Schuster (1989), J. Math. Chem. 3:25-42, doi 10.1007/BF01171883 (*abstract, through search only*),
  a generalised Wegscheider condition. Feinberg (1989), Chem. Eng. Sci., circuit and spanning-forest conditions
  (*second-hand, from Nagy & Tóth, arXiv 1109.4262*).

### Tools for biochemistry and catalysis

We found no built-in check of given forward and reverse constants in COPASI, SBML/BioModels, CATKINAS, CatMAP, Zacros or
Cantera surface mechanisms. This rests on searches; we did not read their documentation.

### What can still be new

We must not claim as new:

- testing detailed balance on a published model, or finding one that fails;
- cycle conditions that need no thermo data, including for a combustion mechanism (Schmitz 2000);
- the smallest correction in the least-squares norm.

We found no precedent for these, and can say only that:

- the smallest worst-case factor (max norm), with one cycle that proves it;
- guaranteed error bounds that allow for the printed digits, and a certificate a separate program can re-check, for given
  forward and reverse rate constants;
- a numerical test of the REV rates of a published combustion mechanism;
- a scan of many mechanisms that gives a size for each.

Going from least squares to the max norm is standard linear programming, so in our view it is a small novelty on its own.

## The fewest entries to leave out

N(T, F) in [count-survey.md](count-survey.md) is the smallest number of entries to leave out so that some thermo data bring
all others within a factor F at T. Third search, 2026-12-30.

**The problem and the method are known.** Each entry asks for two linear inequalities on the free energies. Asking for the
fewest constraints to delete from a system without a solution is the *minimum IIS cover* problem, the complement of the
*maximum feasible subsystem* problem (MAX FS). An IIS is an irreducible infeasible subsystem; ours are violating cycles.

| Part of our method | Where it was before us |
|---|---|
| N as a covering problem: every violating cycle must lose an entry | Parker & Ryan (1996); Amaldi et al. (2003) credit the covering view to Gleeson and Ryan |
| Violating cycles as vertices of a polyhedron given by the Farkas lemma | Gleeson and Ryan, as cited by Amaldi et al. (2003) and Pfetsch (2008) |
| Cycles are made when they are needed, by a linear program whose costs are the current LP solution | Parker & Ryan (1996); it is method "Single" in Pfetsch (2008) |
| A lower bound from the linear program of the covering problem | Pfetsch (2008) uses this relaxation inside branch-and-cut. Our fractional packing of cycles is its dual, so by LP duality it gives nothing stronger |
| An exact answer | Parker & Ryan and Pfetsch have exact algorithms. We stop at two bounds, which meet only in some cases, so theirs go further. Our later splitting into cases (a tree) is branch-and-bound, which they had too |

**What differs, and it is little.** An entry has two inequalities but counts once; Pfetsch treats an equation as a pair of
opposite inequalities and says weights are easy to add, and in any solution at most one of our two can fail, so this is no
new problem. We list all short cycles first, which uses that many reactions have the same net change. The weights are exact
fractions, each cycle is closed exactly, and its violation is shown in ball arithmetic with room for the printed digits, so
a separate program can check both bounds. We saw no such certificate in the parts of these papers that we read. For a related
problem, the smallest IIS of a mixed-integer program, Fischetti (2026) reports exact certificates for both bounds.

**The count for detailed balance.** Our searches (51 to 62 below) found no count of the fewest reactions, or fewest
rate constants, that keep a kinetic model from agreeing with some thermo data. The nearest are counts of other things:

- **Jenkinson & Goutsias (2011)**, BMC Syst. Biol. 5:64. *In part, see above.* 8 of 18 independent cycle conditions fail in
  one model. That counts conditions, not reactions, and which independent conditions one tests is a choice.
- **Buerger et al. (2017)**, "A big data framework to validate thermodynamic data for chemical species", Combust. Flame
  176:584-591, preprint of 7 November 2016 from the Cambridge repository. *In part: abstract, method, and passages found
  by keyword.* Enthalpies of formation of 920 species against each other through balanced reactions. The species with
  the largest errors are excluded one after another, and the number excluded is given for three thresholds. A count of
  species, by a heuristic; we saw no claim that it is the smallest, and no rate constants.
- **Simons & Washburn (2026)**, arXiv 2607.02784. *In part: abstract and start of the text.* Equilibrium constants from enzyme
  kinetics against measured ones, one reaction at a time: 18 of 21 records within a factor 2. It needs thermo data.
- **De Martino et al. (2013)**, arXiv 1310.3693. *Abstract only.* Counts infeasible cycles of fluxes in metabolic networks, not
  of rate constants.
- **Milinanni et al. (2026)**, arXiv 2610.17155. *In part: abstract, introduction, section 2.1 to eq. 9.* Penalises violated
  Wegscheider conditions while parameters are fitted. No count in what we read.

**Sources on the covering problem**

- **Parker & Ryan (1996)**, "Finding the minimum weight IIS cover of an infeasible system of linear inequalities", Ann. Math.
  Artif. Intell. 17:107-126, doi 10.1007/BF02284626. *Abstract only*; the rest is behind a paywall. What the table says beyond
  the abstract is from Pfetsch and Amaldi et al.
- **Amaldi, Pfetsch & Trotter (2003)**, "On the maximum feasible subsystem problem, IISs and IIS-hypergraphs", Math. Program.
  Ser. A 95:533-554, doi 10.1007/s10107-002-0363-5. *In part: abstract, sections 1 and 2, start of section 3, in a preprint of 2002.*
- **Pfetsch (2008)**, "Branch-and-cut for the maximum feasible subsystem problem", SIAM J. Optim. 19:21-38, doi
  10.1137/050645828. *In part: abstract and sections 1 to 3.2.2, in ZIB-Report 05-46 of 2005.* Finding a violated IIS inequality is
  NP-hard in general, so it uses heuristics, as we do.
- **Amaldi & Kann (1995)**, Theor. Comput. Sci. 147:181-210, on the complexity of MAX FS. *Not opened.* We read the *abstract only* of
  their "On the approximability of some NP-hard minimization problems for linear systems", ECCC TR96-015: the fewest relations to
  violate cannot be approximated within any constant factor unless P = NP. That is for general systems, not proved for ours.
- **Chinneck**, tutorial slides of CPAIOR'07. *In part, by keyword*: give every constraint a slack and minimise the sum, which
  is also the first step of our upper bound. His book "Feasibility and Infeasibility in Optimization": *not opened*.
- **Fischetti (2026)**, arXiv 2611.39046. *In part: abstract and start of the introduction.*

## What we could not get

- Full text of the silane paper (2020).
- Yalamanchi's thesis (2022).
- The LLNL and KAUST web tools in use. The LLNL one needs an account, and we do not sign up for sites.
- The default tolerances of the Ansys inspector.
- Full text of Mhadeshwar et al. (2003), Tischer & Deutschmann (2026) and Feinberg (1989), the body of Yang et al. (2006),
  the additional files of Jenkinson et al. (2010) and Jenkinson & Goutsias (2011), and the DETCHEM manual.
- Full text of Parker & Ryan (1996).
- USC Mech II: the official links answer HTTP 400. It is in `data/mechanisms.toml` without hashes or counts.

Yalamanchi et al. (2020) name collision-limit violations in two of the versions listed in `data/mechanisms.toml`: 63
directions in AramcoMech 3.0 and 4 in FFCM-1, all in the Supporting Information. The 11 of their Table 1 are for AramcoMech
1.3, which is not listed there. We found no other text that names a violation in a version listed there.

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

Second search, thermodynamic consistency, same day:

19. `Colquhoun Dowsland Beato Plested 2004 "How to impose microscopic reversibility in complex reaction mechanisms" Biophysical Journal`
20. `Yang Bruno Hlavacek Pearson 2006 "On imposing detailed balance in complex reaction mechanisms" Biophysical Journal least squares correction rate constants`
21. `violations of detailed balance in published kinetic models survey BioModels database thermodynamically infeasible rate constants Wegscheider conditions checked models`
22. `linear programming minimal adjustment rate constants thermodynamic feasibility kinetic model Wegscheider detailed balance "thermodynamically" closest consistent parameters biochemical reaction systems Jenkinson Goutsias`
23. `thermodynamic consistency microkinetic models published surface mechanisms violate survey forward reverse rate constants entropic enthalpic inconsistency Mhadeshwar Wang Vlachos`
24. `combustion mechanism reverse rate coefficients explicitly specified inconsistent with equilibrium constant "thermodynamically inconsistent" CHEMKIN REV keyword n-heptane LLNL equilibrium composition error`
25. `atmospheric chemistry mechanism forward and reverse rate constants thermodynamic consistency detailed balance violation cycles stratospheric OR tropospheric OR planetary atmospheres kinetics network`
26. `Mhadeshwar thermodynamic consistency literature mechanisms ethylene hydrogenation ammonia synthesis hydrogen oxidation assess "thermodynamic" consistency microkinetic`
27. `"thermodynamic consistency" published kinetic models checked "Haldane" OR "Wegscheider" violated many models repository SBML audit thermodynamically inconsistent models fraction`
28. `ion channel Markov models published violate microscopic reversibility survey of models checked detailed balance loops ModelDB`
29. `reconciling inconsistent kinetic and thermodynamic rate constants set biochemical network closest thermodynamically consistent rate constants least squares log`
30. `explicit reverse Arrhenius parameters in published combustion mechanism do not satisfy equilibrium, forward and reverse rate parameters thermodynamic inconsistency found hydrogen OR methane OR DME mechanism "reverse rate" "not consistent with" thermochemistry`
31. `Kooij astrochemical kinetic database KIDA UMIST forward reverse reactions detailed balance check thermodynamic inconsistency endothermic reactions many reactions flagged`
32. `Mhadeshwar Wang Vlachos 2003 thermodynamic consistency surface reaction mechanisms full text pdf literature mechanisms "thermodynamic inconsistency" H2 oxidation Pt enthalpic entropic consistency violated by published mechanisms citing`
33. `surface reaction mechanism platinum Deutschmann thermodynamically inconsistent rate constants forward backward adjust "thermodynamic consistency" procedure least squares DETCHEM adjustment detailed balance published mechanisms compared`
34. `Chebyshev OR minimax OR "infinity norm" OR "maximum cycle" detailed balance violation rate constants "cycle affinity" linear programming duality minimal perturbation Kolmogorov criterion reversible Markov chain`
35. `detailed balance check forward reverse rates mechanism tropospheric chemistry JPL IUPAC PAN N2O5 HO2NO2 equilibrium constant ratio of kf/kr inconsistent evaluation thermodynamic cycle test`
36. `Tischer Deutschmann "Thermodynamic consistency of surface reaction mechanisms and its consequences for steady-state solutions" Combustion Theory and Modelling least squares adjustment rate coefficients`
37. `Schoeberl EGF model BIOMD thermodynamically infeasible detailed balance violated other published signaling models checked cycles "detailed balance" parameters rule-based models survey`
38. `Vlad Ross "Thermodynamically based constraints for rate coefficients of large biochemical networks" OR Schuster Schuster "generalization of Wegscheider's condition" detailed balance test kinetic parameters`
39. `combustion mechanism forward and reverse rate constants independently specified detailed reaction mechanism equilibrium constants consistency check hydrogen oxygen mechanism "reverse" rate expressions error thermodynamic equilibrium adiabatic flame temperature wrong`
40. `CATKINAS OR CatMAP OR Zacros OR "Cantera" surface mechanism check thermodynamic consistency reaction loops tool detects inconsistent forward reverse rate constants microkinetic`
41. `COPASI OR SBML OR BioModels automated check "Wegscheider" OR "detailed balance" kinetic model thermodynamic feasibility tool software parameters test`
42. `thermodynamic feasibility kinetic model rational arithmetic exact certificate detailed balance conditions reaction network algorithm interval arithmetic rate constants uncertainty verified`
43. `"null cycles" thermodynamic consistency of reaction mechanisms Journal of Chemical Physics combustion mechanism reverse rate constants`
44. `DETCHEM manual ADJUST tool thermodynamic consistency surface mechanism minimize sum of squares corrections rate coefficients weights`
45. `"thermodynamic consistency" review published surface microkinetic mechanisms "only few" OR "most" mechanisms thermodynamically consistent nickel methane steam reforming checked equilibrium`
46. `Schuster Schuster 1989 "A generalization of Wegscheider's condition" Journal of Mathematical Chemistry detailed balance quasi-steady-state`
47. `Feinberg 1989 "Necessary and sufficient conditions for detailed balancing in mass action systems of arbitrary complexity" Chemical Engineering Science`
48. `duplicate reverse reactions "both forward and reverse" rate coefficients mechanism "violate" thermodynamic equilibrium combustion mechanisms compared irreversible explicit reverse "PLOG" OR "REV" equilibrium composition deviation Cantera long time`
49. `DETCHEM ADJUST "thermodynamically consistent" least squares minimize deviation original rate coefficients surface mechanism Mhadeshwar comparison ammonia decomposition nickel mechanism adjustment`
50. `papers citing Jenkinson Goutsias "thermodynamically consistent model calibration" thermodynamic infeasibility of published kinetic models BioModels cycles tested number of models infeasible`

Third search, the fewest entries to leave out, 2026-12-30:

51. `Parker Ryan "Finding the minimum weight IIS cover of an infeasible system of linear inequalities" 1996`
52. `Amaldi Pfetsch Trotter "On the maximum feasible subsystem problem, IISs and IIS-hypergraphs" pdf`
53. `Pfetsch "Branch-and-Cut for the Maximum Feasible Subsystem Problem" ZIB-Report 05-46`
54. `Chinneck Feasibility and Infeasibility in Optimization tutorial minimum IIS set cover MAX FS`
55. `Amaldi Kann complexity and approximability of finding maximum feasible subsystems of linear relations`
56. `minimum number of rate constants to change to satisfy detailed balance Wegscheider conditions reaction network maximum feasible subsystem`
57. `smallest set of thermodynamically inconsistent reactions kinetic mechanism reverse rate constants Wegscheider cycles count combustion mechanism`
58. `how many reactions violate thermodynamic consistency "reverse rate" kinetic mechanism detailed balance "minimum number" reactions inconsistent`
59. `"detailed balance" OR "Wegscheider" "maximum feasible subsystem" OR "irreducible infeasible subsystem" kinetic rate constants thermodynamic infeasibility`
60. `sparse correction fewest rate constants modified Wegscheider conditions L1 minimization biochemical model thermodynamically infeasible parameters`
61. `thermochemical network inconsistent reactions smallest set to remove "Bound-to-Bound" OR "Active Thermochemical Tables" consistency measure outlier reactions linear programming`
62. `Buerger Akroyd Mosbacher Kraft systematic method to estimate and validate enthalpies of formation using error-cancelling balanced reactions inconsistent reference data`

Not searched: non-English literature, and theses beyond the one listed. In the second search we did not go through the
full lists of papers that cite the closest sources.
