# Can an ignition delay be proved?

**For hydrogen, yes. For methane with GRI-Mech 3.0, not at a reasonable cost with this method.** For stoichiometric hydrogen/air at 1100 K and
1 atm in an adiabatic constant-volume reactor, the LLNL hydrogen mechanism as printed first reaches T0 + 400 K at a time in

    [7.8290331879886e-05, 7.8290331879888e-05] s

which is a width of 5.3e-15 of the delay. A separate checker re-checks the certificate in 12 s. For methane/air at 1500 K the
same kind of bound would grow by a factor of about 1.8e33 where a real error grows by 354. Paying for that takes a solution
with about 40 correct digits and an estimated 26 CPU days with our code. Another bound (moving coordinates) grows by about 1.5e4 there, with
its rates enclosed over whole steps and not only sampled. The path and the product of the steps are still floating point, so this proves
nothing about methane. It does make a checker worth building. We have not built it.

This is a statement about a model: a mechanism, its thermo data and an ideal reactor. It says nothing about how long real
hydrogen takes to ignite. The uncertainty of the rate coefficients is many orders of magnitude larger than this width.

Code: [experiments/vign1](../experiments/vign1/). Tests: [tests/test_vign1.py](../tests/test_vign1.py) and
[tests/test_vign1_enclose.py](../tests/test_vign1_enclose.py).

## 1. The claim and what it assumes

> For the mechanism and thermo files with the SHA-256 in the certificate, read as printed, the reactor model below and the
> given initial state, the solution exists up to time b, T < T0 + 400 K on all of [0, a], and T > T0 + 400 K at b.

So the first time at which T = T0 + 400 K lies in [a, b]. "First" is part of what is checked. That T rises there is not needed.

The rise, 400 K here, is part of the certificate, and the checker requires it to be above 0. T starts at T0, so for a rise of 0 or
less there is nothing to wait for. With a = 0 nothing is checked before a, so a certificate could then "prove" a false first time.
A version without this check was on main for a short time; we found the gap by reading the code. The four
hydrogen intervals of section 4 have a rise of 400 K and a > 0, so they are not affected.

- **Reactor.** Homogeneous, adiabatic, constant volume, ideal gas, mass-action kinetics, no transport.
- **Files.** `h2_v1b_mech.txt` and `h2_v1a_therm.txt` from LLNL; addresses and hashes are in
  [data/mechanisms.toml](../data/mechanisms.toml). Every decimal is read as an exact rational. Third bodies and falloff are used
  as the file states them. SRI falloff is not supported and is refused. The files are not in this repository.
- **Constants**, which the files do not state: R = 8.31446261815324 J/(mol K), 1 cal = 4.184 J, standard pressure 101325 Pa.
- **Initial state.** H2 : O2 : N2 = 2 : 1 : 3.76, all other species exactly zero, T0 = 1100 K, p = 101325 Pa.
- **NASA polynomials.** For each species one range is used, the one that holds at T0, and the checker shows that T stays where
  the file prescribes it: between 1000 and 1710 K here (Tmid of OH is 1710 K). A run through a Tmid is refused. There the
  right-hand side can jump, so one would have to say what a solution is; with T' > 0 shown at the crossing the two halves
  could be joined. We did not need this for hydrogen.
- **Trusted:** `check.py`, `reactor.py`, the readers `chemcert.mechanism` and `chemcert.reader`, Python's integers,
  and the ball arithmetic of python-flint. Not trusted: `search.py`, which makes the certificate.

**Conservation.** The elements and the energy are eliminated exactly, not approximated. At a given T they are linear in the
concentrations, so H2, O2 and H2O follow from T and the others. The state is x = (T, H, O, OH, HO2, H2O2); N2 is constant.

**Positivity** of the concentrations is not used. What the argument needs is a positive temperature, heat capacity, falloff
third-body concentration and falloff centre, and nonzero denominators. The checker shows each on the whole tube.

## 2. The argument

The certificate is a chain of polynomials p(t), piece after piece from t = 0, and positive piecewise linear bounds w_i(t).
Write e = x − p for the error, d = p' − f(p) for the defect, and J for the Jacobian of f. The checker shows, on every subinterval:

1. at t = 0 and wherever p or w jumps, w_i after ≥ w_i before + |jump of p_i|, with w = 0 "before" t = 0;
2. on the box |x − p| ≤ w, the temperature is in the NASA range and f and J are defined and bounded;
3. w_i' > J_ii w_i + Σ_{j≠i} |J_ij| w_j + |d_i|, with J enclosed over the box and d over the subinterval.

**Then |e_i| ≤ w_i for every i, up to the end of the last piece, and the solution exists that long.**

*Proof.* While x is in the box, e' = f(x) − f(p) − d = A e − d, where A is the mean of J over the segment from p to x. The box is
convex, so the segment is in it and the entries of A lie in the enclosures of J. Consider a time at which |e_i| = w_i for
some i and |e_j| ≤ w_j for all j. Since w_i > 0, e_i is not zero and |e_i| is differentiable there, with

    |e_i|' ≤ J_ii |e_i| + Σ_{j≠i} |J_ij| |e_j| + |d_i| < w_i'

by 3. Two cases. If |e_i| = w_i at the start of a piece or subinterval, the right derivative of |e_i| − w_i is below 0, so it is negative
just after. At the first later return to 0 the left derivative is below 0 as well, but coming from below it must be ≥ 0: a
contradiction. By 1 this carries over each joint. So x never leaves the box. The boxes over one piece form a
compact set on which f is smooth, so the solution cannot stop existing inside it and continues to the end of the piece. ∎

Condition 2 is about the assumed tube, and the proof closes it: the box is assumed only as long as x is in it, and x cannot
be the first to leave.

**How 3 is checked.** On a subinterval w is linear and J and d are replaced by constant bounds, so the right side of 3 is linear in t and
its largest value is at an end. Both ends are checked. The defect is bounded by Taylor's theorem in ball arithmetic with 160 bits,
J with 64 bits.

**The event.** T ≤ p_T + w_T < T0 + 400 K is checked on [0, a], and T ≥ p_T − w_T > T0 + 400 K at b. The rest is the
intermediate value theorem. For a = 0 the first part is only T0 < T0 + rise, which is the check that the rise is above 0.

**The start.** With all radicals at zero, relative errors make no sense, but the bounds here are absolute and f is analytic at zero
concentration. The first step is like any other.

## 3. Growth decides it

An error made at the start grows with the chemistry. A bound grows at least as fast, and the excess is what kills a proof. We
measured this in floating point before building anything (`growth.py`, `scaling.py`):

- a) one logarithmic norm with the best fixed weights;
- b) componentwise bounds, as in section 2;
- c) componentwise bounds in moving orthogonal coordinates, as in Lohner's method.

Growth up to T0 + 400 K, with each component measured against its own value at that time:

| Mixture | Variables | True | b) | c) |
|---|---|---|---|---|
| Hydrogen/air, 1100 K, 1 atm | 6 | 121 | **317** | 4400 |
| Hydrogen/air, 1200 K, 1 atm | 6 | 56 | **154** | 6800 |
| Methane/air, 1500 K, 1 atm, GRI-Mech 3.0 without N and C3 reactions | 29 | 354 | 1.7e33 | **810** |
| Methane/air, 1500 K, 1 atm, GRI-Mech 3.0 | 48 | 354 | 1.8e33 | **817** |

a) is hopeless even for hydrogen: 3.7e64 against a true 4.4e8 at 1100 K, with fixed scaling. For b) and c) the fixed scaling gives the same picture.
The methane rows use 600 steps. For the 29-variable case 1200 steps changed 354, 1.7e33 and 810 to 309, 1.2e33 and 620. The order of magnitude is
settled, the digits are not.

For hydrogen b) loses a factor of 2.6, so it was used. For methane it loses a factor of 5e30. The likely reason is that |J_ij|
ignores the cancellation between couplings of opposite sign, over a delay that is 14 times longer (1.1 ms); we did not isolate it.

c) in this table is a best case. It uses the propagator of whole steps, and a proof also pays for what happens inside a step and where the
coordinates change (section 5).

**Second order.** J is enclosed over a box, so the box itself makes the growth larger. Measured for hydrogen at 1100 K, a
relative box width r multiplies the final bound by about exp(71 r) (`boxes.py`: 7.10e-9 at r = 1e-6, 7.62e-9 at 1e-3, 1.45e-8 at
1e-2). The proof closes while the bound from the linear theory is below max r exp(−71 r) = 1/(71e), about 5e-3. The number that must be
below 1, 71 times the relative bound, is 3e-9 for the certificate above. Hydrogen needs no unusual precision: the cheap certificate below uses
polynomials of degree 12 with 60 bits.

For methane, b) with a growth of 1.8e33 needs relative defects of about 1e-40, if the constant exp(71 r) and the ratio of
bound to defect are like those of hydrogen (we did not measure them for methane). Ball arithmetic can do that, so b) is not impossible, only expensive:
section 5.

## 4. Certificates

All for stoichiometric hydrogen/air at 1 atm, T0 + 400 K. Each was accepted by `check.py`. Times are for one process.

| T0 | Settings | Interval / s | Relative width | Pieces / subintervals | Search | Check |
|---|---|---|---|---|---|---|
| 1100 K | default | [7.8290331879886e-05, 7.8290331879888e-05] | 5.3e-15 | 59 / 734 | 24 s | 12 s |
| 1100 K | wide | [7.8290331877335e-05, 7.8290331882439e-05] | 6.6e-11 | 55 / 424 | 20 s | 9 s |
| 1100 K | cheap | [7.8290283137314e-05, 7.8290380622445e-05] | 1.3e-6 | 103 / 149 | 8 s | 2.3 s |
| 1200 K | default | [4.2117526789952e-05, 4.2117526789953e-05] | 5.1e-17 | 46 / 672 | 20 s | 11 s |

The printed decimals are rounded outward; `check.py` also prints the exact fractions. With them it prints what the verdict rests
on: the model, the constants, the name and SHA-256 of both input files, and what the readers ignored in them. The cheap setting is near the limit: its largest relative bound
is 1e-2, and four searches at looser or neighbouring settings failed because the bounds left the box.

**Against Cantera 3.2.0** (`IdealGasReactor`; relative and absolute tolerance in the first column; distance to the nearest end of the default interval):

| Tolerances | 1100 K, Cantera / s | Off by | In the default / wide / cheap interval | 1200 K, off by |
|---|---|---|---|---|
| 1e-9, 1e-15 (default) | 7.829029784e-05 | 4.3e-7 | no / no / yes | 2.7e-7 |
| 1e-12, 1e-20 | 7.829033187000e-05 | 1.3e-10 | no / no / yes | 7.1e-11 |
| 1e-14, 1e-24 | 7.82903318798e-05 | 8.6e-13 | no / yes / yes | 4.9e-13 |

So the narrow interval does not contain the tight Cantera run, because it is narrower than Cantera's error. Cantera converges
towards the interval as the tolerance shrinks. At its default tolerances it is off by 4 parts in ten million, far
less than the rate coefficients are uncertain by.

**A small system with an outside answer.** For A + B → B + B, A + B → C + B with constant heat capacities the delay is an integral. SciPy's
quadrature gives it to double precision, and it agrees with the certified 1.30908665132401218e-06 s (relative width 2e-18).

**Tests.** The checker rejects certificates with a changed coefficient, a shrunken bound, a dropped piece, a rise of 0 or
below, a negative pressure or amount, and others (`tampered` in the test file). f agrees with Cantera to 1e-11 and J with differences to 1e-7. All of it takes 12 s.

## 5. Larger mechanisms

Estimated from timings of single steps along a floating-point trajectory (`scaling.py`), not from finished runs. The same
estimate for hydrogen gives 72 pieces, 8 s for the solution and 12 s for the bounds; the real run had 59 pieces and took 11.5 s and 12.0 s.

| Tolerance 1e-16, degree 24, as for hydrogen | Hydrogen | GRI without N and C3 | GRI-Mech 3.0 |
|---|---|---|---|
| Variables | 6 | 29 | 48 |
| One Jacobian over a box | 1.3 ms | 25 ms | 44 ms |
| One defect | 15 ms | 0.28 s | 0.47 s |
| One Taylor piece | 0.1 s | 1.9 s | 3.0 s |
| Taylor pieces needed | 72 | 16 000 | 47 000 |
| Solution, one process | 8 s | 8 h | 39 h |
| Bounds, and again for the check | 12 s | 1.3 h | 7 h |
| Bounds, if the pieces were not limited by stiffness | – | 107 s | 182 s |

The explicit Taylor series needs steps of about 2e-8 s for GRI-Mech 3.0, set by the fastest reaction and not by the solution. This affects only the
untrusted search, which may use any method. An implicit or collocation solution should allow the last row (353 subintervals). That row
leaves out the extra work of c). The number of pieces is uncertain by a factor of about 2: it comes from eight points or fewer.

These are the costs at the tolerance that was enough for hydrogen. With c) it should be about enough for methane too (below). With b) it is not:
at tolerance 1e-40 and degree 48 we measured 54 s per piece and steps of 2.5e-8 s for GRI-Mech 3.0. That gives 42 000 pieces, 26 days for the
solution and 14 h for the bounds and for the check. Our Taylor code recomputes the whole series for each new term; better code
could cut the 26 days, by perhaps 10 times (a guess), but not the 14 h.
(`scaling.py gri30 --tolerance 1e-40 --degree 48 --points 2 --settle 8`; this takes 16 minutes.)

**What c) costs a proof** (`frames.py`, floats). Write the error as e = S Q z, with a scaling S fixed at the largest values. Growth, measured as in section 3:

| Coordinates Q, number of subintervals | Hydrogen, 1100 K | GRI without N and C3 | GRI-Mech 3.0 |
|---|---|---|---|
| True; b) | 121; 317 | 354; 1.7e33 | 354; 1.8e33 |
| Constant on each of 1260 equal subintervals | 6e12 | 2e27 | 5e45 |
| Eigenvectors of J, 1260 equal | 180 | 1e12 | 2e16 |
| Following the solution exactly, 1260 equal | 6200 | 3500 | 3400 |
| The same as polynomials of degree 4, 1260 equal | 6e5 | 1e165 | 1e133 |
| The same, shorter where Q turns fast: gain per subinterval at most exp(0.4) | 1.4e4 (377) | 1.7e4 (585) | 9e6 (619) |
| The same, at most exp(0.2) | 1.0e4 (396) | 1.6e4 (630) | 2.8e5 (675) |
| **The same, at most exp(0.1)** | 7.8e3 (461) | 1.4e4 (683) | **7.4e4** (744) |

Q follows the solution if Q' = Q K, K skew, makes Qᵀ J Q − K triangular (J scaled by S). A certificate can hold a polynomial P near Q, not exactly orthogonal; z then
grows with the entries of P⁻¹(J P − P'), taken here as the largest at 9 points of the subinterval. The error of P times the fastest rate (about 5e8 /s) is what fails
on equal steps, near t = 0 and where two fast rates cross. Short steps there remove it. Constant coordinates lose at the joints all along, and inside the
subintervals, half of that in a twentieth of them (near t = 0, and where C2H3, CH2CHO and OH dominate the coordinates). Eigenvectors lose at the joints
(looked at for 29 variables). With 360 to 5040 equal steps GRI-Mech 3.0 gives 1e45 to 3e48 for constant coordinates, 2e12 to 3e20 for eigenvectors and
2700 to 3400 for exact following. If S follows the solution too, exact following gives 4e5 to 2e6.

We had set the limit for "worth building" at 1e6 before measuring. That is a judgement, not derived. 7.4e4 is below it. Equal subintervals alone did not
meet the limit; we added the rule that shortens them after seeing that. With J from every second
time it is 8.5e4, with 17 points instead of 9 the same, with 1684 subintervals 1.6e4.
A relative width of 1e-7 in J costs a factor of 1.2, 1e-6 a factor of 4, and 1e-5 a factor of 450. So the tube must be thin; we estimate that
tolerance 1e-16 is about enough, with little to spare.

**Enclosed instead of sampled** (`enclose.py`). Here the matrix that bounds z' is enclosed in ball arithmetic for every time of a subinterval and
every x with |x_i − x_i(t)| ≤ r |x_i|, |x_i| its largest value there or, if larger, at 3.7 µs. GRI-Mech 3.0; subintervals split in up to 8 parts where that helps:

| Coordinates Q | Subintervals | Sampled | r = 0 | r = 1e-10 | r = 1e-8 | r = 1e-7 | CPU: frame + enclosure |
|---|---|---|---|---|---|---|---|
| As in the table above | 744 | 9.4e5 | 1.4e6 | **1.4e6** | 1.6e6 | 7.3e6 | 0.3 + 0.7 h |
| Following J on the fitted x(t), 16 nodes | 744 | 1.4e5 | 2.6e5 | **3.3e5** | 8.6e6 | 3.2e8 | 0.5 + 0.7 h |
| The same, 32 nodes, shortened again by the exp(0.1) rule | 750 | 1.3e4 | 1.5e4 | **1.5e4** | 4.7e4 | 1.2e6 | 0.7 + 0.7 h |

The rule set before these runs was: build the checker if the growth at r = 1e-10 is below 1e6 for under about 2 CPU hours. **The last two rows meet it, the
first does not.** Without splitting all three give more than 1e108. The first row starts at 9.4e5 because its Q follows a slightly different J. The last row
changes two things at once, so we cannot say which one helped. The frame times are upper estimates from wall times. Finding the parts to split adds 0.2 h.

What this does not show. x(t) is a fit to a floating-point trajectory (tolerance 1e-9) and its defect was not looked at. It jumps where subintervals meet,
in the first two rows at 287 of 743 joints by more than 2e-10 of |x_i|, so no single solution stays in the tube r = 1e-10; a real certificate needs a better x(t). The growth is a
floating-point product, and the change of P and x at the joints is not in it (for P it is rounding, about 1e-14). It is one mechanism, one temperature,
pressure and mixture, and we chose the splitting, the 32 nodes and the second shortening after seeing earlier results.

So for methane at a reasonable cost two things are missing:

1. A checker for c), with P in the certificate. It has to enclose P⁻¹(J P − P') as a function of time: an interval for J times an interval for P would lose the
   cancellation below the diagonal. The enclosure above does this; the joints, the defect and the growth in ball arithmetic are missing.
2. A stiff solver of high order that gives polynomials with a defect small enough.

A third limit is the NASA breakpoints. GRI-Mech 3.0 has a species with Tmid = 1478 K and most at 1000 K, so 1500 K was chosen to avoid
crossings. A start below 1478 K needs the crossing argument of section 1.

## 6. Earlier work

**We found no precedent in what we read** for a proved interval on an ignition delay, or for a validated integration of a detailed combustion
mechanism. Several of these sources we know only from the abstract, so this is weak evidence.

| Source | What is bounded | Size, stiffness, ignition | Read |
|---|---|---|---|
| Scott and Barton 2010 [1] | Componentwise bounds in time for kinetics models over a range of parameters, using reaction invariants | Several case studies; no ignition mentioned | Abstract |
| Singer and Barton 2006 [2] | Solutions of parameter-dependent ODEs, by differential inequalities | Two examples | Abstract |
| Neumaier 1993 [3] | Distance to a given approximate solution, by logarithmic norms; aimed at stiff problems | Theory, no numerical results | Introduction |
| Nedialkov and Jackson 2001 [4] | Interval Taylor and Hermite–Obreschkoff methods, Lohner's coordinates | Says that the error term limits the step on stiff problems even for the implicit formula; no kinetics | Full text |
| ARCH-COMP 2021 [5] | Reachable sets of the Robertson problem, 3 species, stiff, to t = 40: four tools (Ariadne, CORA, DynIbex, JuliaReach) finish | 22 to 5094 s and 3400 to 123 677 steps; width of x + y + z from 1.2e-9 to 1.4e-3; no temperature, no ignition | Robertson section |
| Matsue and Takayasu 2019 [6] | Blow-up times of ODEs with exponential nonlinearity, with thermal runaway as motivation | A discretised heat equation; another event and no mechanism | Part |
| Feyzishendi et al. 2025 [7] | Machine-checked bounds on concentrations in isothermal reactors | Small networks; the authors call the bounds quite broad | Abstract, introduction |
| Qian and Platzer 2026 [8] | Reachable sets from an untrusted search, checked by a proof checker | Polynomial right-hand sides | Abstract, introduction |
| Lin and Stadtherr 2006 [9] | ODEs with interval parameters by Taylor models | Bioreactor kinetics, pendulum | Part |
| Walawska and Wilczak 2015 [10] | Implicit Hermite–Obreschkoff for variational equations | Few variables, not stiff kinetics | Part |

The method of section 2 is a componentwise differential inequality around an approximate solution, so its parts are known. The closest are [1] for
kinetics with invariants, [3] for the approximate solution, and [8] for separating search and checker. We did not
read a paper on VNODE-LP, COSY or Flow* themselves; what we know of them is from the sources above. Adjoint methods estimate the error of a computed
delay but do not bound it; we saw only titles and abstracts.

1. J. K. Scott, P. I. Barton, Comput. Chem. Eng. 34 (2010) 717–731, doi:10.1016/j.compchemeng.2009.11.021
2. A. B. Singer, P. I. Barton, SIAM J. Sci. Comput. 27 (2006) 2167–2182, doi:10.1137/040604388
3. A. Neumaier, "Global, rigorous and realistic bounds for the solution of dissipative differential equations. Part I: Theory" (1993), arnold-neumaier.at/ms/ode.pdf
4. N. S. Nedialkov, K. R. Jackson, "Some recent advances in validated methods for IVPs for ODEs" (2001)
5. L. Geretti et al., ARCH-COMP21 category report: continuous and hybrid systems with nonlinear dynamics (2021), section 3.1
6. K. Matsue, A. Takayasu, arXiv:1902.01842
7. Feyzishendi et al., "Formal verification of isothermal chemical reactors", arXiv:2509.01130
8. Qian, Platzer, "Proof Checking Continuous Reachability", arXiv:2611.25303
9. Y. Lin, M. A. Stadtherr, validated solution of ODEs with interval parameters, REC 2006
10. I. Walawska, D. Wilczak, arXiv:1509.07388

## 7. Verdict

| Question | Answer | Basis |
|---|---|---|
| Hydrogen-size mechanisms, one NASA range | **Go** | Proved intervals at 1100 and 1200 K, checked in 12 s |
| Methane with bound b) | **No-go** on cost | Growth 1.8e33 against 354, floating point; about 40 digits and 26 CPU days estimated |
| Methane with bound c) | **Go** for a checker; no proof yet | Growth 1.5e4 at r = 1e-10 with enclosed rates, about 1.6 CPU hours; path and product in floating point; no checker, no stiff solver |

- **Proved**, given the trusted code: the intervals of section 4.
- **Tested:** f and J against Cantera and differences, the small system against quadrature, rejection of damaged certificates.
- **Enclosed**, but only around a fitted path: the matrices behind the second table on c) in section 5.
- **Measured without proof:** all growth factors, the timings, exp(71 r), the Cantera errors.
- **Estimated:** the costs in section 5 for the two methane mechanisms.
- **Conjectured:** that the growth for c) stays of that order around a true solution, with the joints and the defect included.

Only one mechanism, one mixture, one pressure and two temperatures were tried. Near the explosion limits the growth can be much larger, and we have not looked.

## 8. Commands

    uv run python experiments/vign1/growth.py --t0 1100
    uv run python experiments/vign1/boxes.py
    uv run python experiments/vign1/scaling.py gri30 --steps 600
    uv run python experiments/vign1/frames.py gri30     # also h2 and gri30-c2; 17 minutes the first time, on a busy machine
    uv run python experiments/vign1/enclose.py gri30 --all --parts 8 --nodes 32    # about 1.6 CPU hours; --nodes 0: first row
    uv run python experiments/vign1/search.py out/h2.json
    uv run python experiments/vign1/check.py out/h2.json cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt
    uv run python experiments/vign1/compare.py out/h2.json

The 16-node row is from an earlier `enclose.py` (commit "[Ignition] Let the frame follow the fitted solution"), before the second shortening; `--nodes 16` now shortens as well.

"Wide" is `--tolerance 1e-12 --degree 24 --bits 60 --order 16 --growth-step 0.2`. "Cheap" is `--tolerance 1e-9 --degree 12 --bits 60
--order 12 --growth-step 0.4 --kelvin-step 8 --box 0.01`. The certificates (about 0.4 MB) are not committed; the search makes them again.
