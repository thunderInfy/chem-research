# Can an ignition delay be proved?

**A hole in the reader, found and repaired on 2026-12-29.** Inside REACTIONS our reader took a line whose first word is SPEC or SPECIES for a species list. A reaction that starts
with a species of that name was dropped without a remark, and the checker could then print VERIFIED for a mechanism without that reaction ([a forged methane certificate](attack-moving-frame.md#forged-methane-certificates) showed it).
We repaired it the same day: the reader refuses what it does not understand exactly, and every line is accounted for ([the rule](attack-moving-frame.md#the-reader-after-the-repair)). Later attacks that day found more misreadings of unusual
input, which are repaired too. Every verdict in this note was first made with a reader that had the hole. **The certificates, for hydrogen and for methane at 1 and at 10 atm, were then checked again with the repaired reader and accepted.** On 31 December 2026 both methane certificates were accepted again, with [today's files](#the-files-today-and-what-was-checked-with-them).

**Yes, for a hydrogen mechanism, and for one methane mixture at two pressures with GRI-Mech 3.0.** For stoichiometric hydrogen/air at 1100 K and
1 atm in an adiabatic constant-volume reactor, the LLNL hydrogen mechanism as printed first reaches T0 + 400 K at a time in

    [7.8290331879886e-05, 7.8290331879888e-05] s

The interval in the certificate is a pair of exact fractions; its width is 5.3e-15 of the delay. The decimals above are these fractions rounded outward, and their width is 2.56e-14 of the delay. A separate checker re-checks the certificate in 12 s. For stoichiometric methane/air at 1500 K and 1 atm in the same reactor, GRI-Mech 3.0 as printed
first reaches T0 + 400 K at a time in

    [1.10020155838986887224850e-03, 1.10020155838986887224882e-03] s

This needed another bound and another checker, which takes 78 CPU minutes and rejected the certificate at first (section 4). A second engine has attacked it: the mathematics held, and one hole, a file
that changes between two readings, was found and is repaired ([attack-moving-frame.md](attack-moving-frame.md)). The hole in the reader named at the top was found later and is repaired too.

The same methane problem at 10 atm, fixed in advance and run once with the same settings and the same checker, was accepted too:

    [1.72156346870215747409058e-04, 1.72156346870215747409111e-04] s

With the bound used for hydrogen, methane was too expensive for our explicit Taylor code: at 1 atm the bound would grow by a factor of about 1.8e33 where a real error grows by 354 (both measured in floats). Paying for that takes a solution
with about 40 correct digits, an estimated 26 CPU days with that code. We did not try the hydrogen bound with a collocation solution at a tolerance of about 1e-40, so we do not say that it is out of reach. The bound in moving coordinates grows by
about 1.5e4 there.

These are statements about a model: a mechanism, its thermo data and an ideal reactor. They say nothing about how long real
hydrogen or methane takes to ignite. The uncertainty of the rate coefficients is many orders of magnitude larger than these widths.
One interval for all mechanisms with rates within a small factor of the printed ones: [ignition-family.md](ignition-family.md).
How far the delay moves when 120 of the 325 reactions of GRI-Mech 3.0 are left out, or only the 106 that change a species with N, with seven more methane certificates: [reduction-error.md](reduction-error.md).

Code: [experiments/vign1](../experiments/vign1/). Tests: [tests/test_vign1.py](../tests/test_vign1.py) and
[tests/test_vign1_enclose.py](../tests/test_vign1_enclose.py), [tests/test_vign1_collocation.py](../tests/test_vign1_collocation.py),
[tests/test_vign1_check_frame.py](../tests/test_vign1_check_frame.py), [tests/test_vign1_unknown.py](../tests/test_vign1_unknown.py), [tests/test_vign1_attack_frame.py](../tests/test_vign1_attack_frame.py),
[tests/test_vign1_cases.py](../tests/test_vign1_cases.py).

## 1. The claim and what it assumes

> For the mechanism and thermo files with the SHA-256 in the certificate, read as printed, the reactor model of
> [ignition-model.md](ignition-model.md) and the given initial state, the solution exists up to time b, T < T0 + 400 K on all of [0, a], and T > T0 + 400 K at b.

Part 1 of [ignition-model.md](ignition-model.md) has the vector field f with every formula. It also says what "as printed" means: each decimal in a file is the exact rational number it denotes (section 1.1 there). The list below is a summary.

So the first time at which T = T0 + 400 K lies in [a, b]. "First" is part of what is checked. That T rises there is not needed.

The rise, 400 K here, is part of the certificate, and the checker requires it to be above 0. T starts at T0, so for a rise of 0
there is nothing to wait for. A target below T0 may be reached later or never; we do not treat that case. With a = 0 nothing is checked before a, so a certificate could then "prove" a false first time.
A version without this check was on main for a short time; we found the gap by reading the code. The five
hydrogen intervals of section 4 (four from `check.py`, one in the moving frame) and the two for methane have a rise of 400 K and a > 0, so they are not affected.

- **Reactor.** Homogeneous, adiabatic, constant volume, ideal gas, mass-action kinetics, no transport.
- **Files.** Hydrogen: `h2_v1b_mech.txt` and `h2_v1a_therm.txt` from LLNL. Methane: `grimech30.dat` and `thermo30.dat` of GRI-Mech 3.0. Addresses are in
  [data/mechanisms.toml](../data/mechanisms.toml). SHA-256:

      d4743672e08e0290f0dc6e4f21f1c93a8ba4489e249d5f158a28fb4198dd408b  h2_v1b_mech.txt
      f0bcea410d1920f7af8242810cee8c8d4270f24f735de3a5d95e55794113bb58  h2_v1a_therm.txt
      a7726208619d27b50e43b9fb6b27dc0a737003c049cc79e0a849bc75301cd763  grimech30.dat
      8d918b771aa965fe05e8c8f1f7e926a5326ebc90e7fc923ce129dc118b634dcc  thermo30.dat

  Every decimal is read as an exact rational. Third bodies and falloff are used
  as the file states them. SRI falloff is not supported and is refused. The files are not in this repository.
- **Constants**, which the files do not state: R = 8.31446261815324 J/(mol K), 1 cal = 4.184 J, standard pressure 101325 Pa.
- **Initial state.** Hydrogen: H2 : O2 : N2 = 2 : 1 : 3.76, T0 = 1100 K (in section 4 also 1200 K), p = 101325 Pa. Methane: CH4 : O2 : N2 = 1 : 2 : 7.52, T0 = 1500 K, p = 101325 Pa and
  1013250 Pa. All other species start at exactly zero. A species that is in no reaction except as a third-body efficiency, and has no given amount, is dropped: `ar` in the hydrogen file.
  Its amount is zero, so this changes nothing ([ignition-model.md](ignition-model.md), section 1.3).
- **NASA polynomials.** For each species one range is used, chosen at T0: the high one if Tmid <= T0, so also for Tmid = T0, else the low one ([ignition-model.md](ignition-model.md), section 1.5).
  The checker shows that T stays strictly inside the range: between 1000 and 1710 K for hydrogen (Tmid of OH is 1710 K), between 1478 and 3000 K for methane. A run through a Tmid is refused. There the
  right-hand side can jump, so one would have to say what a solution is. To join two halves at a Tmid, T' > 0 at the crossing is not enough. The enthalpy h of the two ranges must also agree at Tmid,
  or one must say what jumps there: if T and the concentrations are continuous, the energy jumps by the difference; if the energy is kept, as in our elimination, T or the base concentrations jump. We did not need this for hydrogen or methane.
- **Trusted:** `check.py` (for the certificates in the moving frame also `check_frame.py`), `reactor.py`, the readers `chemcert.source`, `chemcert.mechanism` and `chemcert.reader`,
  the constants and small helpers they take from `chemcert.balance_check`, `chemcert.check` and `chemcert.outward`,
  Python itself, the ball arithmetic of python-flint, and NumPy's doubles: bounds are rounded up with `nextafter`, which has to be right and needs gradual underflow (no flush to zero).
  Not trusted: `search.py` and `certify.py`, which make the certificates. It is not assumed that the files stay the same during a run:
  each is read once, and the hash, the parser and the printed remarks use the same bytes.

**Conservation.** The elements and the energy are eliminated exactly, not approximated. At a given T they are linear in the
concentrations, so H2, O2 and H2O follow from T and the others. The state is x = (T, H, O, OH, HO2, H2O2); N2 is constant.

**Positivity** of the concentrations is not used. What the argument needs is a positive temperature; for Troe
reactions a positive third-body concentration and falloff centre (logarithms are taken); for every falloff reaction, Lindemann too, k_inf + k_0 [M] not zero; and a heat capacity and other denominators that are not zero
([ignition-model.md](ignition-model.md#23-ten-points), section 2.3, point 10). The checker shows each on the whole tube.

## 2. The argument

**Words.** Used in this sense in the whole note.

- *Piece*: a time interval on which p is one polynomial.
- *Subinterval*: one of the intervals into which a piece is cut. In `check.py` w is linear on it, and J and d are enclosed over it. In `check_frame.py` the matrix P is one polynomial on it.
- *Part*: only in `check_frame.py`, one of the equal intervals into which a subinterval is cut, often a single one. M, g and the tube are enclosed over it. (The code and section 2.1 of [ignition-model.md](ignition-model.md) call the subintervals of `check.py` parts.)
- *Step*: one of the intervals, 8 or more, into which `check_frame.py` cuts a part. There w is linear on a step. The steps of the numerical methods in sections 3 and 5 are something else.
- *Growth*: the factor by which an error, or a bound for it, grows from shortly after the start to T0 + 400 K, by the linear theory and in floats. Section 3 says how the components are measured.
- *Floor*: a small positive size per variable, used in place of |x_i| where |x_i| is smaller, because the radicals start at 0. The half width of the tube of `check_frame.py` is ρ_i = r max(|x_i|, floor_i), with the largest |x_i| on the part and r the tube width in the certificate.

The certificate is a chain of polynomials p(t), piece after piece from t = 0, and positive piecewise linear bounds w_i(t).
Write e = x − p for the error, d = p' − f(p) for the defect, and J for the Jacobian of f. A prime is the derivative with respect to the time t in seconds. The checker shows, on every subinterval:

1. where two subintervals meet, w_i after ≥ w_i before + |jump of p_i|; inside a piece p has no jump, so there w must only not fall. At t = 0 the values "before" are w = 0 and p = x(0);
2. on the box |x − p| ≤ w, the temperature is in the NASA range and f and J are defined and bounded;
3. w_i' > J_ii w_i + Σ_{j≠i} |J_ij| w_j + |d_i|, with J enclosed over the box and d over the subinterval. Here J_ii stands for the upper end of its enclosure, with its sign, and |J_ij| and |d_i| for upper bounds of the absolute values.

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
its largest value is at an end. Both ends are checked. (Section 2.1 of [ignition-model.md](ignition-model.md) lists what the program computes, in order; section 2.2 does it for the moving frame.) The defect is bounded by Taylor's theorem in ball arithmetic with 160 bits,
J with 64 bits.

**The event.** T ≤ p_T + w_T < T0 + 400 K is checked on [0, a], and T ≥ p_T − w_T > T0 + 400 K at b. The rest is the
intermediate value theorem. For a = 0 the first part is only T0 < T0 + rise, which is the check that the rise is above 0.

**The start.** With all radicals at zero, relative errors make no sense, but the bounds here are absolute. f is analytic at zero
concentration of the radicals wherever the conditions under Positivity in section 1 hold. The checker shows this on the first box as on every other, so the first subinterval needs no special treatment.

### The same argument in a moving frame

`check_frame.py` checks another kind of certificate, for bound c) of section 3. Here x is all free variables, e = x − p and d = p' − f(p) as above, S is a fixed
positive diagonal matrix, and on each subinterval P(s), s in [−1, 1], is a matrix polynomial. Write e = S P z. The tube is |x_i − p_i| ≤ ρ_i, with one number ρ_i per
variable and part of a subinterval. The checker shows:

1. the parts cover [0, b] without a gap or an overlap, in integers;
2. on the tube the temperature is in the NASA range and f and J are defined and bounded;
3. P is invertible on the part, since |I − V P| < 1 in the row-sum norm for some V (the code asks for more: below 1/2); M_ii is above the diagonal and M_ij above the absolute value of the other entries of
   P⁻¹(S⁻¹ J(y) S P − P') for every y in the tube and every time of the part, with P' = dP/dt (not dP/ds); g ≥ |P⁻¹| S⁻¹ |d| there;
4. w is positive and linear on each of the steps that divide a part, w' > M w + g at both ends of each step, and w does not fall at any boundary: between steps, parts, subintervals and pieces. There are 8 equal steps, and where the
   checker finds no w a step is halved, up to 12 times; it checks in integers that they cover the part;
5. where a piece starts, and at t = 0 (with w = 0 and p = x(0) "before"), w grows by at least |P⁻¹| S⁻¹ |jump of p|. (P does not jump: neighbouring subintervals share the value of P at the joint, so |P_new⁻¹ P_old| = I.
   In both certificates of section 4 the joints are exact and p(0) = x(0) = (T0, 0, …, 0) exactly, so p has no jump at all.)
6. S_i Σ_j max|P_ij| max w_j < ρ_i for every i on every part.

**Then |z_i| ≤ w_i and |x_i − p_i| < ρ_i up to the end of the last piece, and the solution exists that long.**

*Proof.* While x is in the tube, e' = A e − d with A the mean of J over the segment from p to x, so

    z' = P⁻¹(S⁻¹ A S P − P') z − P⁻¹ S⁻¹ d.

The matrix here is an affine function of A (P⁻¹P' does not depend on A), and "M_ii is above" and "M_ij is above the absolute value of" are convex conditions. They hold for each J(y) on the segment, so they hold for the mean. The
proof above, applied to z instead of e, gives |z_i| ≤ w_i as long as x is in the tube; an upward jump of w between two steps only helps. At the start of a part |z| ≤ w by 5 or by the part before, so by 6
x is strictly inside the new tube. If x left a tube later, there would be a first time with |x_i − p_i| = ρ_i. Up to that time |z| ≤ w, so |x_i − p_i| ≤ S_i Σ_j |P_ij| w_j < ρ_i: a
contradiction. The tube over a part is compact and f is smooth on it, so the solution continues. ∎

**How 3 is checked.** An interval for J times an interval for P would lose what cancels in S⁻¹ J S P − P'. So S⁻¹ J S along p is expanded in s (10 terms), V times the product is multiplied out as a polynomial with ball coefficients, and
only then is each entry bounded. The rest of the Taylor series and the change of J from p to y, by the mean value theorem, are added with absolute values. |P⁻¹| ≤ (I − |I − V P|)⁻¹ |V|.
In 4 the right side is linear in t on each step, so the two ends are enough. The floats V and w are proposals; the inequalities are checked in balls (96 bits for M, 160 for the rest).

## 3. Growth decides it

An error made at the start grows with the chemistry. A bound grows at least as fast, and the excess is what kills a proof. We
measured this in floating point before building anything (`growth.py`, `scaling.py`):

- a) one logarithmic norm with the best fixed weights;
- b) componentwise bounds, as in section 2;
- c) componentwise bounds in moving orthogonal coordinates, as in Lohner's method, but turning continuously and not once per step.

Growth up to T0 + 400 K, with each component measured against its own value at that time:

| Mixture | Variables | Error itself | b) | c) |
|---|---|---|---|---|
| Hydrogen/air, 1100 K, 1 atm | 6 | 121 | **317** | 4400 |
| Hydrogen/air, 1200 K, 1 atm | 6 | 56 | **154** | 6800 |
| Methane/air, 1500 K, 1 atm, GRI-Mech 3.0 without N and C3 reactions | 29 | 354 | 1.7e33 | **810** |
| Methane/air, 1500 K, 1 atm, GRI-Mech 3.0 | 48 | 354 | 1.8e33 | **817** |

"Error itself" is the growth of the linearised error along a trajectory in floats. It is measured, not proved. a) is hopeless even for hydrogen: we measured 3.7e64 against 4.4e8 for the error itself at 1100 K, with fixed scaling. For b) and c) the fixed scaling gives the same picture.
The methane rows use 600 steps. For the 29-variable case 1200 steps changed 354, 1.7e33 and 810 to 309, 1.2e33 and 620. So the order of
magnitude was stable in this measurement and the digits were not. Two step numbers prove neither.

For hydrogen b) loses a factor of 2.6, so it was used. For methane it loses a factor of 5e30. The likely reason is that |J_ij|
ignores the cancellation between couplings of opposite sign, over a delay that is 14 times longer (1.1 ms); we did not isolate it.

c) in this table is a best case. It uses the propagator of whole steps, and a proof also pays for what happens inside a step and where the
coordinates change (section 5).

**Second order.** J is enclosed over a box, so the box itself makes the growth larger. Measured for hydrogen at 1100 K, a
relative box width r multiplies the final bound by about exp(71 r) (`boxes.py`: 5.53e-9 at r = 1e-6, 5.94e-9 at 1e-3, 1.13e-8 at
1e-2). The proof closes while the bound from the linear theory is below max r exp(−71 r) = 1/(71e), about 5e-3. The number that must be
below 1, 71 times the relative bound, is 3e-9 for the certificate above. Hydrogen needs no unusual precision: the cheap certificate below uses
polynomials of degree 12 with 60 bits.

For methane, b) with a growth of 1.8e33 needs a tolerance of about 1e-39 in the step control (`--tolerance`). This is an order of magnitude only: the constants are borrowed from hydrogen, and we did not measure them for methane.
For hydrogen the tolerance 1e-16 and the growth 317 gave a relative bound of 3e-9 / 71 = 4e-11, about 1300 times their product. Methane needs a relative bound below 1/(71e) = 5.2e-3, so a tolerance below 5.2e-3 / (1300 · 1.8e33) = 2e-39.
Ball arithmetic can do that, so b) is not impossible, only expensive: section 5.

## 4. Certificates

All for stoichiometric hydrogen/air at 1 atm, T0 + 400 K. Each was accepted by `check.py`. Times are for one process.

| T0 | Settings | Interval / s | Relative width | Pieces / subintervals | Search | Check |
|---|---|---|---|---|---|---|
| 1100 K | default | [7.8290331879886e-05, 7.8290331879888e-05] | 5.3e-15 | 59 / 734 | 24 s | 12 s |
| 1100 K | wide | [7.8290331878016e-05, 7.8290331881758e-05] | 4.8e-11 | 55 / 424 | 20 s | 9 s |
| 1100 K | cheap | [7.8290287174984e-05, 7.8290376584774e-05] | 1.2e-6 | 103 / 149 | 8 s | 2.3 s |
| 1200 K | default | [4.2117526789952e-05, 4.2117526789953e-05] | 5.1e-17 | 46 / 672 | 20 s | 11 s |

The column "Relative width" gives b − a of the exact fractions in the certificate over the delay, rounded up; `check.py` prints the width of the printed decimals, which is larger for
the two default rows (2.56e-14 at 1100 K and 2.38e-14 at 1200 K).
We made the intervals again on 2026-12-29 at the commit "[Notes] The reader hole is repaired: the certificates and the survey of all mechanisms were checked again with the repaired reader"; the times are from the first version of the table (commit 8a2046d). That version was made before `euler`, the untrusted float function that
proposes the bounds, was rewritten in 17eb4d4, and it had wider intervals in the rows "wide" and "cheap", which contain the new ones. `check.py` accepted both versions. The default rows did not change.
A test now makes the certificate of the row "cheap" again and compares the interval and the counts with this table (`test_cheap_row_of_the_note`); it is skipped if the hydrogen mechanism could not be downloaded. The other rows have no such test.

The printed decimals are rounded outward; `check.py` also prints the exact fractions. With them it prints what the verdict rests
on: the model, the constants, the name and SHA-256 of both input files, and what the readers ignored in them. The cheap setting is near the limit: its largest relative bound
is 8.8e-3, in a box of 1e-2. Four searches at looser or neighbouring settings failed because the bounds left the box; that was with the old `euler`, and we did not repeat them.

**Against Cantera 3.2.0** (`IdealGasReactor`; relative and absolute tolerance in the first column; distance to the nearest end of the default interval):

| Tolerances | 1100 K, Cantera / s | Off by | In the default / wide / cheap interval | 1200 K, off by |
|---|---|---|---|---|
| 1e-9, 1e-15 (default) | 7.829029784e-05 | 4.3e-7 | no / no / yes | 2.7e-7 |
| 1e-12, 1e-20 | 7.829033187000e-05 | 1.3e-10 | no / no / yes | 7.1e-11 |
| 1e-14, 1e-24 | 7.829033187981966e-05 | 8.6e-13 | no / yes / yes | 4.9e-13 |

So the narrow interval does not contain the tight Cantera run, because it is narrower than Cantera's error. Cantera converges
towards the interval as the tolerance shrinks. At its default tolerances it is off by 4 parts in ten million, far
less than the rate coefficients are uncertain by.

**With the bound in the moving frame** (`certify.py`, `check_frame.py`) the same hydrogen problem at 1100 K gives

    [7.82903318798869796546342e-05, 7.82903318798869796546503e-05] s

which lies inside the default interval of the table. The width is 1.6e-26 s, 2e-22 of the delay. The certificate is
[committed](../experiments/vign1/certificates/hydrogen-1100K.json) (0.69 MB, SHA-256 cdea52a5…3467f): 101 pieces, 655 subintervals, not split. The check takes 53 CPU s (27 s with 2 processes). The two
checkers share the readers, the right-hand side and the enclosures of f and J, so the agreement tests the arguments and the certificates, not the model. The smallest margins:

| Check | Smallest margin | Where |
|---|---|---|
| w' > M w + g | 7.3e-10 of \|w'\| + \|M w + g\| | 2.6e-6 s |
| Tube | bound is at most 3.1e-11 of ρ | OH at 2.6e-8 s |
| Event | 1.4e-18 K, with an error bound of 1.9e-19 K for T | the same at a and at b |
| Joint | none needed: p has no jump, also not at t = 0 | |

The first margin is the difference of the two sides over the sum of their absolute values, so about 1.5e-9 of w'. It says little about the result: w is made so that the inequality holds with little to spare. The interval is about 8.6 times wider than the bound needs, by choice:
(1.41e-18 + 1.85e-19)/1.85e-19 from the printed margins, in doubles. The checker's line "jumps of p: largest part of w 1.00e+00" at t = 0 is not a jump: it rounds the 0 up to the smallest double.

### One methane mixture with GRI-Mech 3.0

For CH4 : O2 : N2 = 1 : 2 : 7.52 at T0 = 1500 K and 101325 Pa, all other species exactly zero, `check_frame.py` accepts the certificate of `certify.py`: with GRI-Mech 3.0 as printed and the
reactor of section 1, T first reaches T0 + 400 K at a time in

    [1.10020155838986887224850e-03, 1.10020155838986887224882e-03] s

The width is 3.1e-25 s, 2.8e-22 of the delay. This holds for this mixture, temperature and pressure, and for no other. It is a statement about the model, as for hydrogen.
The NASA range that the checker shows T to stay in is 1478 to 3000 K.

The certificate has 132 pieces, 953 subintervals and 1285 parts, for 48 variables. It is 23.37 MB, so it is not committed; the first command in section 8 for it makes it again (89 CPU minutes; 129 in a second run, which gave [the same bytes](#the-files-today-and-what-was-checked-with-them)).
Its SHA-256 is `c98f37c1e6a2cd36ef9d100f61e761cb9adb579148f4bc62bb56cf4f2aa40205`; the output of the checker is in the [records](../experiments/vign1/records/README.md). The check took 78 CPU minutes (50 minutes with 2 processes on a busy machine). The smallest margins:

| Check | Smallest margin | Where |
|---|---|---|
| w' > M w + g | 5.0e-10 of \|w'\| + \|M w + g\| | 5.8e-5 s |
| Tube | bound is at most 1.2e-6 of ρ | HCCOH at 6.9e-5 s |
| Event | 3.4e-18 K, with an error bound of 3.3e-19 K for T | the same at a and at b |
| Joint | none needed: p has no jump, also not at t = 0 | |

**The first run was rejected**, and we changed the checker after seeing that. It stopped at subinterval 409 of 0 to 952 (5.6e-4 s) with "no bound found on a subinterval". That message means that the checker
found no w to test. No inequality had failed.

The checker proposes w step by step. Where w' > M w + g fails at the left end of a step for a variable that decays fast (−h M_ii > 1, h the length of the step), it raises the left end of that variable by an amount made from how much is missing, which depends on all variables, and from its own M_ii,
for at most 200 rounds. This is a Jacobi iteration, and it converges only if the fast variables are coupled weakly. At subinterval 409 there are 20 of them. Each alone decays with h M_ii ≤ −1.50, but
together they have a mode with only −0.023, mostly in three coordinates of the frame (numbers 28, 30 and 31, which are not single species). The iteration matrix has spectral radius 1.46, so the values grew
until the rounds ran out. In the two subintervals before, it is 0.08 and 0.03. A w does exist there: a multiple of the leading eigenvector of M, growing slowly in time, satisfies the inequality at both ends of the
whole step in ball arithmetic. (We tried this for the first step only, outside the checker, and did not compare that w with the tube.) The largest eigenvalue of h M is only 0.003.

*The change.* Where no w is found, the step is halved, up to 12 times, and after both halves the longer length is tried again, from the next position on. Halved once at subinterval 409, the slowest mode of the variables that are still fast is −1.25, the spectral radius 0.01, and 6 rounds are enough.
This is not half of −0.023: a variable is fast if −h M_ii > 1, so with half the h fewer of the 20 variables count, and the slow mode is no longer among them. (We infer this from the rule; the old set would give about −0.0115. We did not compute it again.)
The inequalities, their margins and the certificate are as before. Each step is checked with its own length, and the steps have to add up to the part in integers. Six of the 1285 parts needed it
(in subintervals 409, 411, 414, 415, 423 and 456), with 16 steps instead of 8. For hydrogen no step is halved, and the interval and the margins are the same as before.

**How far to trust it.** The argument and `check_frame.py` were read by us and attacked by a second engine ([attack-moving-frame.md](attack-moving-frame.md)). It found no error in the mathematics,
and one hole: a file that changes between two readings could get VERIFIED for a mechanism that was not used. Each file is now read once. A second hole, in the reader, was found later and is repaired too (see the top of this note). In that attack forged versions were tried for hydrogen only; later also for the methane certificate at 1 atm ([result](attack-moving-frame.md#forged-methane-certificates)), not for the one at 10 atm. There is no second checker for the methane certificates. For hydrogen `check.py` proves a wider interval that contains this one.
The unproved delays of section 5 agree: the solver's own is inside, and Cantera at its tightest tolerance differs by 1.6e-13.

**f and J for GRI-Mech 3.0 against Cantera** (tested in floats, `attack_cantera.py`). Five states on the methane path. f is compared at our amounts of the base species (CH4, O2, H2O, N2, CO2),
J is relative to the largest |J_ij x_j| of its row.

| t, s | 2.2e-10 | 2.8e-07 | 6.4e-05 | 9.2e-04 | 1.10e-03 |
|---|---|---|---|---|---|
| T, K | 1500.00 | 1500.00 | 1499.95 | 1539.40 | 1892.50 |
| f, relative to f | 1.7e-14 | 3.9e-13 | 2.6e-10 (NNH) | 1.4e-10 (NNH) | 1.6e-11 |
| f, relative to creation + destruction | 1.6e-14 | 1.9e-14 | 1.7e-14 | 5.8e-15 | 1.4e-14 |
| J | 1.0e-06 | 4.3e-09 | 3.7e-08 | 2.0e-08 | 2.0e-08 |

The two values above 1e-10 are cancellation: creation and destruction of NNH agree to about 5 digits, and against their sum the difference is round-off. J is limited by the difference quotients: at the three of these states where
we changed the steps (the first, third and last), the largest differences moved with them. With 100 times smaller steps in the amounts 1.0e-06 became 1.1e-08, with 10 times larger steps in T 3.7e-08 became 1.2e-09.

Cantera can also get the base species from the elements and the energy alone, without our reduction. In doubles this misses them by up to 2e-21 mol/cm³. At the first state CO2 is only 1.4e-32 mol/cm³, so
the rate of NCO, which is made from it, comes out wrong by a factor of 2.8e7 there, and by 1.8e-7 at the second state. With our amount of CO2 alone put in, NCO agrees to 2e-15 at both. So at these two states the reduction is tested only down to 1e-21 mol/cm³, and not for CO2 itself.

### A blind recomputation

On 2026-12-30 a language model of another family got part 1 of [ignition-model.md](ignition-model.md), with our values and results taken out, and the four mechanism files. It had no web search and none of our code. It wrote its own parser, its own f and its own integrators:
Radau IIA with 13 stages in 128-bit floats on the full system, and SciPy's BDF on the reduced one as a check. Its answer is in [experiments/vign1/blind](../experiments/vign1/blind/README.md), unchanged.

| Case | Its delay / s | Its error estimate / s | In our proved interval |
|---|---|---|---|
| Hydrogen, 1100 K, 1 atm | 7.82903318798869796546422488242e-5 | 8.0e-34 | yes |
| Methane, 1500 K, 1 atm | 1.10020155838986887224865870004e-3 | 1.2e-32 | yes |
| Methane, 1500 K, 10 atm | 1.72156346870215747409084399436e-4 | 1.9e-33 | yes |

All 32 values of f and of the base species in section 1.9 of the model note agree to the 25 digits printed there. The largest relative gap is 3.8e-25. `tests/test_vign1_blind.py` checks both comparisons in exact decimals.

What this shows: the text of part 1 is enough to rebuild f, and at these four states our program computes what the text says. At a few places the text left the reader to guess; the file lists them under `choices`, and we have since written the rules down.

What it does not show: it is no second checker. Its delays are floats with error estimates, not proofs. The mechanism files, the constants and the meaning of the model are the same on both sides, so an error there would not be seen. Both sides were written by language models, which can make the same mistake.

### Reruns with the repaired checker

On 2026-12-29, after the repairs listed in [attack-moving-frame.md](attack-moving-frame.md) (without the one of the hole in the reader, which came later; the certificates were checked again after it, see the top of this note), we ran `check_frame.py` again on both certificates, with 2 processes, Python 3.12.15, python-flint 0.9.0 (FLINT 3.6.0) and NumPy 2.5.5:

| Certificate | Result | Printed width | Time |
|---|---|---|---|
| Hydrogen, 1100 K | VERIFIED, the interval above digit for digit | 1.61e-26 s | 27 s, 53 CPU s |
| Methane, 1500 K | VERIFIED, the interval above digit for digit | 3.20e-25 s | 44 minutes, 73 CPU minutes |

The margins are the ones in the tables above. The printed width is that of the printed ends, so it is a little larger than the width of the certificate (1.6e-26 and 3.1e-25 s). Both runs used these files (SHA-256):

    13c39c0c4849492f0165df5b3accb8bb26a53ab675786b5d15da0b17432eb973  experiments/vign1/check.py
    9367968bddbba511bd09bb51d027408d22ed8ce3559c9e62e7d035b341ec6ad0  experiments/vign1/check_frame.py
    09cf956e1aa21ceed1e683ac1c10973a0b86a0ae118b66a8d7463577b4d08ee4  experiments/vign1/reactor.py
    051e614116476cc9123d3e83e1664ea68285f036727038bd89213a8519122b65  src/chemcert/source.py
    673a7af1a8458286bfca9e955ee6b48aba3c5983472f27b2068cfdce789646ca  src/chemcert/reader.py
    ff0b06ebf807e268a6bdc91f342eb98b24bf6873c542cf4518f06017daf2b7ac  src/chemcert/mechanism.py
    f414b31047a234cad605ab4f426d3b96ac1e346aa3d5776baf358f6aac7729ce  src/chemcert/check.py
    a1ef89f7a95b64a2ac6eb5256a5c3e4b322b55a551b8c105694a058c8c8901d9  src/chemcert/balance_check.py
    005eb1115317ac492853e5ee72ba77e1d499fc1a90d6a3cbf9f52f1f21f7ffb0  src/chemcert/outward.py

The files have changed since; the next part has the current list.

### The files today, and what was checked with them

These are the trusted files of 2026-12-30, with which the runs of this part were made (SHA-256):

    942b050700df8f0c505c42c2eec04548312549c32e2aa9ac8be4aa4954336dba  experiments/vign1/check.py
    516c9f7334a7279e7d67109367f6fda89665e3a38d023676fc611f0a9749f5b1  experiments/vign1/check_frame.py
    51c253153ac925defa19c92b7a46e9ce3743c83112a793714cde0f464b630cac  experiments/vign1/reactor.py
    f45c9f5dad626269ef5dfcc564b3fc8c313a8a07115ca13eb98245f30ed9e25e  src/chemcert/source.py
    77348e3bf17370e2d8b781842618cf166fe61e2dcd3abad92c02c27b06e402a8  src/chemcert/reader.py
    646d65b588d920e6039ed7eaca8bf693e4c24ca7a66712c08017b777f4c7e960  src/chemcert/mechanism.py
    c691883166735838bda873141a7bffd6ec5469e71f04781af558b4b9dee3600e  src/chemcert/check.py
    388ab64ad365ba04db69f01f60d8c8515c8ff06d2ee6b7a1ddaf9b65208fd724  src/chemcert/balance_check.py
    005eb1115317ac492853e5ee72ba77e1d499fc1a90d6a3cbf9f52f1f21f7ffb0  src/chemcert/outward.py

`check.py` changed afterwards, for [reduction-error.md](reduction-error.md): a certificate may state a rule for reactions to leave out. The four runs in section 4 of that note used

    e23211ca9228fddcdd569cbe7e7681ca2697aeea881774f4dceef338a1339534  experiments/vign1/check.py

with the other files as above. After those runs three files changed once more, on 2026-12-31. They are now

    a6c59e24945e344f8d327bd706f868f9bcc8cb25a66353432bd2ee082e7e99ab  experiments/vign1/check.py
    ad02dd2d7b0480e305b79194f7d9b11340048e67165640681ff0470fbb56abdb  experiments/vign1/check_frame.py
    b482a00c9ab4433d4d4e69d4f38864c6c6e513b666318f4ae57bf3ec1462ba42  experiments/vign1/reactor.py

No computation changed. `check.py` and `check_frame.py` now write a line break or another control character in a file name or in a text of the certificate as `\n` and so on, so that no such text can add a line that looks like a verdict. `check.py` and `reactor.py` have new comments at their head.
The six methane checks made before this change were not run again with these files. The three in [section 7 of that note](reduction-error.md#7-the-n-rule-alone-certificates-and-verdicts) were made with them. A certificate without a rule for reactions to leave out is read as before: `tests/test_vign1_reduction.py` compares the reactors of the two methane problems below.

With the files of 2026-12-30 we ran both kinds of hydrogen check again on that day:

| Certificate | Checker | Result |
|---|---|---|
| Hydrogen, 1100 K, committed (cdea52a5…3467f) | `check_frame.py` | VERIFIED, the interval above digit for digit, printed width 1.61e-26 s, the same margins, 79 CPU s |
| Hydrogen, 1100 K, default settings, made again by `search.py` | `check.py` | VERIFIED, the interval of the table digit for digit, 59 pieces, 734 subintervals |

**The methane certificates were made again and checked with these files** on 30 and 31 December 2026, in one run of four steps. The nine files had the SHA-256 above before each step and when we compared them again after the last one.
The commands are those of section 8, the checks with `--jobs 2`. Python 3.12.15, python-flint 0.9.0 (FLINT 3.6.0), NumPy 2.5.5, SciPy 1.18.1. All four steps ended with exit code 0. The outputs of the two checks, the full hashes and the times are in the [records](../experiments/vign1/records/README.md).

| | 1 atm | 10 atm |
|---|---|---|
| SHA-256 of the certificate made again | `c98f37c1…40205`, the recorded one | `392dfca3…b2a48`, the recorded one |
| Size, bytes | 23365319 | 21479720 |
| Result of `check_frame.py` | VERIFIED | VERIFIED |
| Interval, s (all printed digits as before) | [1.10020155838986887224850e-03, 1.10020155838986887224882e-03] | [1.72156346870215747409058e-04, 1.72156346870215747409111e-04] |
| Printed width, s | 3.20e-25 | 5.30e-26 |
| Pieces, subintervals, parts | 132, 953, 1285 | 127, 827, 1001 |
| Smallest margin of w' > M w + g | 5.00e-10, at 5.8e-5 s | 5.15e-10, at 7.4e-5 s |
| Largest bound over tube | 1.15e-6, HCCOH at 6.9e-5 s | 3.99e-7, HOCN at 5.8e-6 s |
| Event: smallest margin, at a and at b | 3.37e-18 K | 2.72e-18 K |
| Event: error bound of T at b | 3.28e-19 K | 2.98e-19 K |
| Search: CPU time, elapsed time | 129 minutes, 186 minutes | 105 minutes, 126 minutes |
| Check: CPU time, elapsed time | 83 minutes, 103 minutes | 63 minutes, 49 minutes |

The interval at 1 atm as exact fractions, in s:

    [1394671165864950653024200517/1267650600228229401496703205376, 1394671165864950653024590459/1267650600228229401496703205376]

The one at 10 atm is the pair of fractions printed below, digit for digit. The margins are plain doubles, for information. They agree with the ones recorded before. The times come from a machine shared with other long runs.
Before this run both certificates were last accepted on 2026-12-29 (recorded in commit c9c9f3b), with older versions of the readers and of the two checkers.

*Byte identity.* Both methane certificates came out the same byte for byte as the recorded ones: size and SHA-256 agree. (We compared the hashes, not the old files.) `certify.py` and `collocation.py` had been changed since the first run, in how they refuse NaN and report a failure, and this did not change the result.
We know this for our machine and these versions only. The search uses floats, so another processor or another version can give other bytes. Then the SHA-256 differs, and the new file needs its own check.
For `search.py` byte identity is recorded for one certificate only, the cheap hydrogen one (commit 72f6386), and not for the one with default settings.

### A second methane case, at 10 atm: the plan

Written on 2026-12-29 and committed before the first run. At this point nothing has been computed at 10 atm, not even a delay in floats.

*The claim to be tested.* For CH4 : O2 : N2 = 1 : 2 : 7.52 at T0 = 1500 K and **1013250 Pa** (10 atm), all other species exactly zero, with GRI-Mech 3.0 as printed and the reactor of section 1
(adiabatic, constant volume), T first reaches T0 + 400 K at a time in an interval [a, b] that the search finds and `check_frame.py` confirms. Only the pressure differs from the case above.

*The settings* are the defaults of `certify.py`, those of the case at 1 atm: degree 20, tolerance 1e-26, limit 0.1, 32 nodes, at most 8 parts, excess 0.005, order 20, 36 bits for P, tube 1e-10, the interval
10 times the estimated bound on each side. One value is set by a rule and not by a number, also at 1 atm: the floor of the tubes is the solution at the end of the first of 600 steps, so it moves with the case. (Added later: the 600 steps are equal in t/t_end + (T − T0)/400 K, which runs from 0 to 2, and not in t. T hardly moves at first, so the first step ends near 2 t_end/600, at 3.7 µs for 1 atm.)

*The rule.* This is the run that counts. The search runs once (`certify.py gri30-10atm`), then `check_frame.py`, as it is in the list of SHA-256 under "Reruns with the repaired checker", reads the certificate and the two GRI files and nothing else.
If the search or the check fails, we report where and why, with numbers. Settings may be changed after that, but then it is a second attempt and is reported next to the first. The checker is not changed.
We stop if search and check together pass 6 CPU hours.

*Afterwards*, in floats and not part of the proof: Cantera's delay at three tolerances against the interval.

### A second methane case, at 10 atm: the result

**VERIFIED on the first run**, with the settings of the plan and the checker unchanged. There was no second attempt. The checker printed (its lines on the constants and input files are left out):

    VERIFIED: from 1500 K, 1013250 Pa, {'CH4': '1', 'O2': '2', 'N2': '7.52'}, T first reaches T0 + 400 K in
      [109117048221564127171294819/633825300114114700748351602688, 109117048221564127171327639/633825300114114700748351602688] s, that is
      [1.72156346870215747409058e-04, 1.72156346870215747409111e-04] s, width 5.30e-26 s
      127 pieces, 827 subintervals, 1001 parts, 3267 s, 3960 CPU s
      The tightest place of each kind of check. These are plain doubles, for information, and not certified:
        jumps of p: largest part of w 1.00e+00, subinterval 0, part 0 (piece 0, t = 0.0000e+00 s)
        w' - M w - g over |w'| + |M w + g|: smallest 5.15e-10, subinterval 415, part 0 (piece 81, t = 7.3563e-05 s)
        steps of w on one part: most 3.20e+01, subinterval 394, part 0 (piece 80, t = 6.0895e-05 s)
        bound of |x - p| over the tube: largest 3.99e-07, variable 41, subinterval 304, part 0 (piece 63, t = 5.7528e-06 s)
        T0 + rise - T - its bound on [0, a], K: smallest 2.72e-18, subinterval 826, part 0 (piece 126, t = 1.7216e-04 s)
        T - its bound - T0 - rise at b, K 2.72e-18, subinterval 826, part 0 (piece 126, t = 1.7216e-04 s)
        bound of |T - p_T| at b, K 2.98e-19, subinterval 826, part 0 (piece 126, t = 1.7216e-04 s)
      Certificate gri30-10atm.json, SHA-256 392dfca3c0a79a334ac9c6edc24bf91af6added38955d7841043f35a753b2a48

The statement is about the exact solution of the stated model, not about real methane. It holds for this mixture, temperature and pressure.

The certificate is 21.48 MB (21479720 bytes) and is not committed; the command in section 8 makes it again (a second run gave [the same bytes](#the-files-today-and-what-was-checked-with-them)). The checker does not print
the SHA-256 of its own files, and the output above does not show them. What is recorded: in the commit of the plan and in the commit of this result, these files have the SHA-256 listed under "Reruns with the repaired checker" (compared later). The mechanism and thermo files are the same two as at 1 atm (SHA-256 `a7726208…` and `8d918b77…`).

The two cases side by side. Same: files, mixture, T0, reactor, event, all settings, checker, 48 variables.

| | 1 atm | 10 atm | What it is |
|---|---|---|---|
| Interval, s | [1.10020155838986887224850e-03, 1.10020155838986887224882e-03] | [1.72156346870215747409058e-04, 1.72156346870215747409111e-04] | proved |
| Printed width, s | 3.20e-25 | 5.30e-26 | proved |
| Width of the certificate over the delay | 2.8e-22 | 3.0e-22 | from the certificate |
| Pieces, subintervals, parts | 132, 953, 1285 | 127, 827, 1001 | counted by the checker |
| Largest bound over tube | 1.2e-6, HCCOH at 6.9e-5 s | 4.0e-7, HOCN at 5.8e-6 s | printed by the checker, in doubles |
| Smallest margin of w' > M w + g | 5.0e-10 | 5.2e-10 | printed by the checker, in doubles |
| Growth at r = 1e-10 (`closing.py`) | 8.5e3 | 5.0e3 | floats |
| Largest bound over tube (`closing.py`) | 3.6e-6 | 8.4e-8 | floats |
| Subintervals above the exp(0.1) limit of the frame | 29 | 0 | floats |
| CPU time of the search | 89 minutes | 107 minutes | measured |
| CPU time of the check | 73 minutes | 66 minutes (54 minutes with 2 processes) | measured |
| Cantera 3.2.0 against the interval, tolerance 1e-9 | −5.6e-9 | −4.5e-9 | floats |
| the same, 1e-12 | −1.1e-11 | −1.5e-11 | floats |
| the same, 1e-14 | −1.6e-13 | −1.4e-13 | floats |

The delay is 6.4 times shorter at ten times the pressure. The CPU times come from a machine shared with other jobs, so the differences between the two cases say little. The second run of both needed 129 and 105 minutes for the search and 83 and 63 minutes for the check.
In the search, one subinterval (397) was refused in one part ("V is not close to the inverse of P") and accepted in two. That is the splitting `certify.py` always does, not a change of settings.

*Cantera.* From tolerance 1e-9 to 1e-12 to 1e-14 its difference from the interval shrinks from 4.5e-9 to 1.5e-11 to 1.4e-13, so what is left follows Cantera's tolerance. This checks the
model and the solution together, in doubles, with the same mechanism files.

*f and J at 10 atm* (`attack_cantera.py`, in floats, five states of this path, from 1.2e-10 s to 1.7216e-4 s). At our amounts of the base species f agrees to 9.4e-11 relative to f (CH, cancellation) and to 2.2e-14
relative to creation + destruction, and J to 2.5e-8. So the falloff reactions were also compared at this pressure. The limit described above for the early states is the same here: with the base species from the
balances alone, NCO is off by 2.3e-4 at the first state.

*Not checked.* Other pressures, temperatures and mixtures. There is no second checker for this certificate, and no forged version of it was tried here. The search was not repeated with other settings.

### Known limits of the float search

An attack on 2026-12-29 ([round 5](attack-moving-frame.md#the-fifth-attack-both-collision-checkers-against-an-independent-implementation)) found inputs for which f or J in floats is wrong or NaN
although every rate constant is a finite double. We did not repair them. Numbers in this table are the attacker's, not repeated by us; pure O at 800 K and 101325 Pa.

| | Where | What happens | Example | Float | Ball arithmetic |
|---|---|---|---|---|---|
| B4 | derivative of a falloff rate, `reactor.py` | terms far apart in size are combined in the wrong order | `2O(+M)=>O2(+M) 1 0 0`, `LOW/1e180 0 0/` | one entry of J: -4.126e-5 | -2.602e-5 |
| B5 | the same | an intermediate product overflows | kinf = 1e-150, `LOW/1e20 0 0/`, `O/1e-170/` | NaN in J | 2.320e10 |
| B6 | many states at once, `reactor.py` and `collocation.py` | overflow or 0/0 without an exception; the same state alone raises one. `batch` in `collocation.py` now raises one too | kinf = k0 = 1e-310 | NaN in f and J, now an ArithmeticError | f about 9.1e-316 |
| B7 | product of rate constant and amounts, `reactor.py` | underflow before a large factor | kinf = 1e-150, `LOW/1e-170 0 0/` | f = -0.0 | 9.104e-176 |
| B8 | exponential, `reactor.py` | exp(-E/RT) underflows before it is multiplied by a large factor | `2O+M=>O2+M 1 0 640000`, `O/1e100/` | f = -0.0 | 3.339e-253 |

**Such a value cannot give a false VERIFIED** (by reading the code). Both checkers evaluate f and J only in ball arithmetic (`reactor.at(ball)` in `Model` of `check.py`, which `check_frame.py` uses too). What the search computes in floats
reaches a certificate only as a proposal, and each is tested in balls:

| Float value of f or J | Reaches the certificate as | Tested by |
|---|---|---|
| Newton steps and first guess (`collocation.py`), after a residual in ball arithmetic | the polynomials p | the defect p' - f(p) over every whole subinterval |
| trajectory (`scaling.py`) | the scaling S, the floor and the width of the tube | the bound of \|x - p\| must stay inside the tube |
| J along the path (`closing.py`) | the frame P and the lengths of the subintervals | \|I - VP\| < 1/2, and w' > M w + g with M and g enclosed for the whole tube |
| slope of T at the end (`certify.py`) | the ends a and b | T < T0 + rise on [0, a] and T > T0 + rise at b |
| eigenvalues at midpoints of ball values (`search.py`) | the number of parts of a subinterval | jump, coverage and growth in `check.py` |

The checkers also use doubles for bounds that were rounded up from balls, and in proposals of their own for V and w, which they test in balls in the same way. So a wrong or NaN value makes the search fail, makes it slow, gives a certificate that is rejected, or does no harm.
That is a loss of reach, for extreme numbers such as 1e-310 or 1e180, and not of rigour.

**What a failed search says.** `search.py`, `collocation.py` and `certify.py` end with one line `UNKNOWN: no certificate found, <reason>` and exit code 1, the code of the checkers for UNKNOWN. They write no certificate and leave an existing
file as it is. Before, they ended in a traceback. An evaluation at many states at once that overflows, meets 0/0 or gives a value that is not finite is now an error that names the range of T.
The solver then halves the step as before, and if the step becomes too short, the reason includes the last cause. It does the same if a term of its error estimate is NaN or infinite, or comes from a ball without bounds
(whose middle is 0 in python-flint). Before, a NaN passed the comparison with the tolerance and the step was accepted. The step length and the bounds in `search.py`, the split of a subinterval in `closing.py` and the bound on the error of the
delay in `certify.py` are now protected in the same way ([test_vign1_nan.py](../tests/test_vign1_nan.py)). The certificate of the hydrogen case is the same byte for byte. Any other exception is a mistake in the program and keeps its traceback.

B4 to B8 themselves are not repaired: the formulas in floats still give the wrong or lost values of the table, and a user meets them as UNKNOWN, as a slow search, or not at all. We ran all five with a made-up species A for O, pure A at
1100 K ([test_vign1_unknown.py](../tests/test_vign1_unknown.py)). B6 ends in UNKNOWN; the first evaluation, at a single state, already overflows. **B4 succeeds:** the entry of J is wrong in floats there too (-3.32e-5, in balls -2.22e-5),
but the Newton steps still converge, and `check_frame.py` says VERIFIED, as `check.py` does for the certificate of `search.py`. B5, B7 and B8 give no certificate:

| | `search.py` | `collocation.py` | `certify.py` |
|---|---|---|---|
| B5 | UNKNOWN: a denominator that is not proven nonzero | UNKNOWN: array must not contain infs or NaNs | as `collocation.py` |
| B7 | UNKNOWN: the last Taylor terms are all 0 | a path, delay 2.35e178 s (not proven) | UNKNOWN: no bound on the error of the delay, because the slope of T is -0.0 in floats |
| B8 | UNKNOWN: the last Taylor terms are all 0 | a path, delay 2.12e253 s (not proven), after 12,198 pieces and 339 CPU s | UNKNOWN: cannot convert float NaN to integer, after 42,902 pieces and 1400 CPU s |

- B5: J is NaN at the first state, and the ODE solver of SciPy refuses it. In balls the amount of D2 at the start contains 0, so [M] does too when D2 counts with efficiency 1. With `D2/1E-170/` as well, `search.py` ends as for B7.
- B7 and B8: f is 0 in floats, but the solver of `collocation.py` takes its residual in balls, so it still finds a path.
- B8 was run with 880000 K instead of 640000 K, which gives E/T = 800 at 1100 K as in the table (at 640000 K nothing underflows there). It is slow because J is 0 in floats up to about 1181 K: Newton's method is then a fixed-point iteration, and
  a piece gains less than 0.01 K.
- The NaN of `certify.py` for B8 was located in the run with 820000 K, which ends with the same words: at 1e229 s some neighbouring times of the path are equal in doubles, and the difference quotient in `frames.py` is 0/0. We did not repair it.
- The tests use coarser settings for B7 and B8, and 820000 K for B8, to stay short.

### Settings and tests

**How many bits P needs.** For hydrogen. P is stored rounded to a fixed number of bits after the binary point; the checker uses the rounded P, so this costs sharpness and not rigour.

| Bits | 12 | 20 | 30 | **36** | 42 | 48 |
|---|---|---|---|---|---|---|
| Certificate / MB | 0.40 | 0.46 | 0.60 | **0.69** | 0.78 | 0.87 |
| Bound on the error of T at the end / K | rejected | 6.3e-17 | 1.0e-18 | **1.9e-19** | 1.7e-19 | 1.7e-19 |

At 20 bits the bound is too large for the chosen a and b, and the certificate is rejected there. We chose 36 after seeing this table.

**A small system with an outside answer.** For A + B → B + B, A + B → C + B with constant heat capacities the delay is an integral. The certified interval is

    [1.30908665132401225291e-06, 1.30908665132401225549e-06] s

with the ends rounded outward (relative width 2.0e-18). SciPy's quadrature, asked for a relative error of 1e-13, gives the double 1.3090866513240122e-06 s. Its exact value lies below the interval, by 6.9e-23 s or 5.3e-17 of the delay.
Half the spacing of doubles there is 1.06e-22 s, so no double is closer to the interval.

**Tests.** The checker rejects the certificates we tried with a changed coefficient (a small enough change is harmless and passes), a shrunken bound, a dropped piece, a rise of 0 or
below, a negative pressure or amount, and others (`tampered` in the test file). For hydrogen f agrees with Cantera to 1e-11 and J with differences to 1e-7. A stronger test of J, for hydrogen and methane, compares it with the derivative of f in exact arithmetic modulo a large prime. It is evidence and no proof ([ignition-model.md, section 1.10](ignition-model.md#110-j-is-the-derivative-of-f)). For GRI-Mech 3.0 a test compares f with Cantera's own `gri30.yaml` at two states away from the path: dT/dt and all 53 species agree to 1.7e-14. Nine reactions are too small in these sums to be tested by them, so another test compares the forward and reverse rate of each of the 325 reactions, at three temperatures: they agree to 3.5e-14 ([ignition-model.md](ignition-model.md), section 1.9). On the path the difference is up to 2.6e-10 of f, by cancellation: see the table on f and J above. All of it takes 12 s.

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
The tolerance 1e-40 is about ten times tighter than the estimate of section 3. The cost hardly depends on that: at degree 48 a factor of 10 in the tolerance changes the step by 10^(1/48), about 5 %.

**What c) costs a proof** (`frames.py`, floats). Write the error as e = S Q z, with a scaling S fixed at the largest values. Growth, measured as in section 3:

| Coordinates Q, number of subintervals | Hydrogen, 1100 K | GRI without N and C3 | GRI-Mech 3.0 |
|---|---|---|---|
| Error itself; b) | 121; 317 | 354; 1.7e33 | 354; 1.8e33 |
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
every x with |x_i − x_i(t)| ≤ r |x_i|, |x_i| its largest value there or, if larger, at 3.7 µs. (That is the end of the first of the 600 steps of section 3, which are equal in t/t_end + (T − T0)/400 K. For hydrogen the time is 1e-8 s.) GRI-Mech 3.0; subintervals split in up to 8 parts where that helps:

| Coordinates Q | Subintervals | Sampled | r = 0 | r = 1e-10 | r = 1e-8 | r = 1e-7 | CPU: frame + enclosure |
|---|---|---|---|---|---|---|---|
| As in the table above | 744 | 9.4e5 | 1.4e6 | **1.4e6** | 1.6e6 | 7.3e6 | 0.3 + 0.7 h |
| Following J on the fitted x(t), 16 nodes | 744 | 1.4e5 | 2.6e5 | **3.3e5** | 8.6e6 | 3.2e8 | 0.5 + 0.7 h |
| The same, 32 nodes, shortened again by the exp(0.1) rule | 750 | 1.3e4 | 1.5e4 | **1.5e4** | 4.7e4 | 1.2e6 | 0.7 + 0.7 h |

The rule set before these runs was: build the checker if the growth at r = 1e-10 is below 1e6 for under about 2 CPU hours. **The last two rows meet it, the
first does not.** Without splitting all three give more than 1e108. The first row starts at 9.4e5 because its Q follows a slightly different J. The last row
changes two things at once, so we cannot say which one helped. One of its subintervals, at 1.433e-07 s, stayed above that limit
(exp(0.184)), because 32 nodes allow no shorter one. The frame times are upper estimates from wall times. Finding the parts to split adds 0.2 h.

What these three rows do not show (the next part looks at some of it). x(t) is a fit to a floating-point trajectory (tolerance 1e-9) and its defect was not looked at. It jumps where subintervals meet,
in the first two rows at 287 of 743 joints by more than 2e-10 of |x_i|, so no single solution stays in the tube r = 1e-10; a real certificate needs a better x(t). The growth is a
floating-point product, and the change of P and x at the joints is not in it (for P it is rounding, about 1e-14). It is one mechanism, one temperature,
pressure and mixture, and we chose the splitting, the 32 nodes and the second shortening after seeing earlier results.

**A better x(t)** (`collocation.py`). One polynomial of degree 20 after another, from t = 0 with all radicals exactly zero. Each satisfies the equations at the 20 Radau
points of its piece. Newton's method in floats finds it, but the residual is evaluated with 160 bits and the correction repeated until it is small enough.
All coefficients are integers times a power of two that is fixed per variable, so each piece starts exactly where the last one ended: every jump is 0.
The step is chosen so that the length times the defect, looked at in three points, stays below 1e-26 of |x_i|, or of its value at 3.7 µs if that is larger (at 1e-8 s for hydrogen).

| Case | Degree, tolerance | Pieces | Solver, CPU | Delay in s, **not proven** |
|---|---|---|---|---|
| Hydrogen, 1100 K | 20, 1e-26 | 101 | 12 s | 7.82903318798869796546422488230e-5 |
| | 20, 1e-22 | 53 | 8 s | 7.82903318798869796546422488372e-5 |
| | 16, 1e-22 | 79 | 9 s | 7.82903318798869796546422488431e-5 |
| GRI-Mech 3.0 without N and C3 | 20, 1e-26 | 131 | 499 s | 1.09843119412353263692513950089e-3 |
| | 20, 1e-22 | 82 | 254 s | 1.09843119412353263692513913783e-3 |
| | 16, 1e-22 | 131 | 300 s | 1.09843119412353263692513931398e-3 |
| GRI-Mech 3.0 | 20, 1e-26 | 132 | 847 s | 1.10020155838986887224865870003e-3 |
| | 20, 1e-22 | 86 | 419 s | 1.10020155838986887224865867389e-3 |

The hydrogen delays lie in both proven intervals of section 4. The one of `check.py`, whose certificate comes from the Taylor code, tests the solver to 14 digits. The one in the moving frame has a relative width of 2e-22 and tests it to about 21 digits; its certificate was made from this solver, but the checker does not trust that. The settings agree to a relative
3e-28 for hydrogen, 4e-25 for the reduced methane case and 3e-26 for GRI-Mech 3.0. They share one code and one first guess, so
this shows convergence, not correctness. Cantera 3.2.0 at its tightest tolerance (1e-14) differs by 1.4e-13 for the reduced case and 1.6e-13 for GRI-Mech 3.0,
and at 1e-12 by 1.4e-11 and 1.1e-11.
This comparison first dropped reactions in which N2 is only a collider (H + O2 + N2 = HO2 + N2) from Cantera's reduced mechanism; both codes now use the same 205 reactions in the reduced case.

**Its defect.** Collocation makes x' − f(x) zero at the nodes, so we enclose it over whole parts of each piece with the function of the checker (`Model.defect`).
For GRI-Mech 3.0 the largest value of length times defect is 2.7e-25 of the unit above (of 400 K for T), in T at 7.3e-11 s; the median over the subintervals is 4e-27.

**Would the bound close?** (`closing.py`) We let the frame follow J on the new x(t) (32 nodes), enclosed the matrix M for a tube of relative width r, and solved
z' = M z + |P⁻¹ S⁻¹ defect| from the rounding at t = 0 to the end, with |P_new⁻¹ P_old| at each joint. The table compares the resulting bound of |x_i − x_i(t)| with the
tube r max(|x_i|, value at 3.7 µs), for each variable on each subinterval. Below 1 it closes. The rule set before the runs asks for less than 0.1 at some r ≤ 1e-8, and
less than about 3 CPU hours for solver, frame and enclosures together.

| Case | Subintervals | Growth at r = 1e-10 | Largest bound / tube, r = 1e-10 | r = 1e-8 | Where | CPU, all steps |
|---|---|---|---|---|---|---|
| Hydrogen, 1100 K | 655 | 6.8e3 | 2.5e-11 | 2.5e-13 | OH at 2.6e-8 s | 0.05 h |
| GRI-Mech 3.0 without N and C3 | 954 | 5.4e3 | 4.2e-8 | 4.2e-10 | C at 2.2e-7 s | 1.1 h |
| GRI-Mech 3.0 | 953 | 8.5e3 | **3.6e-6** | 4.1e-8 | HCCOH at 6.9e-5 s | 1.4 h |

**By that rule it closes.** For GRI-Mech 3.0 the bound is at most 3.6e-6 of the tube at r = 1e-10. The CPU time is 0.24 h for the solution, 0.10 h for the frame, 0.29 h for the defect and
0.78 h for the enclosures, 0.16 h of that to find the parts to split. Nearly all of the bound comes from the defect. Without it, only the rounding at t = 0 and the
joints are left, and the ratio is 5e-18. Leaving out the joints changes no digit shown. So the tolerance could be looser: at 1e-22 the bound should be about 1e4 times
larger, still below the limit for GRI-Mech 3.0. That is an estimate, we did not run it. Close to t = 0, where the radicals start from zero, the ratio is below 2e-7.

Enclosed here: M for the tube around x(t) rounded to floats, and the defect. In floats, so not proven: the largest |P| and |P⁻¹| (at 9 points per subinterval),
the solution z, and its maximum inside a subinterval. As a check of `closing.py` we compared, for hydrogen at every third subinterval, the bound for the 1e-22 solution with its distance
to the 1e-26 solution: the distance is at most 1e-4 of the bound. So we saw no sign that the bound is too small, and it is far from sharp there. This is weak evidence: both solutions come from one code and may share an error that their distance does not show. The bound on the error of the delay that comes out (1.5e-26 s for GRI-Mech 3.0) is therefore an estimate. The checker of section 4 does these steps in ball arithmetic.

The frame has a new difficulty. From about 8.3e-4 s on, a pair of eigenvalues of J near −6.7e6 /s is complex (looked at in the reduced case). This does not stop Qᵀ J Q − K from being triangular: for every Q there is a skew K that does it. The trouble is the rotation. No fixed Q makes
Qᵀ J Q itself triangular, so K does not die out and Q keeps turning, with a fast flip every 1e-5 s or so. There 29 subintervals (32 in the reduced case) stay above the exp(0.1) limit, up to exp(0.92). Splitting them for the enclosure was enough.

Changed after seeing results: the step control. It first looked at the defect only at the start of a piece. A test with a known solution showed that in the fast variables the defect between
the nodes can be up to about 1e6 times larger. It now also looks at two points between nodes, and all solutions in the table were computed after that. The rule was not changed.

What was missing after this was a checker for c), with x(t) and P in the certificate, and with |P|, |P⁻¹|, the joints, z and the crossing of T0 + 400 K in ball arithmetic. `check_frame.py` is that checker;
sections 2 and 4 have the argument and the results.

Another limit is the NASA breakpoints. GRI-Mech 3.0 has a species with Tmid = 1478 K and most at 1000 K, so 1500 K was chosen to avoid
crossings. A run that crosses 1478 K, or any other Tmid, needs the crossing argument of section 1, with the enthalpies at Tmid.

## 6. Earlier work

We searched and read for this on 2026-12-30: [prior-art-ignition.md](prior-art-ignition.md) has the sources, quotations, queries and what we could not read.

**The parts of the method are known; the result as a whole we did not find.** No source we read gives a proved interval for the ignition delay of a
detailed combustion mechanism with its temperature equation, or a validated integration of one. Important texts are still unread, among them the
full papers of Scott and Barton (2010) and Singer and Barton (2006) and the thesis of Marcowitz (1973).

- **Application:** Morozov, Reviznikov and Gidaspov (2025, doi:10.22363/2658-4670-2025-33-2-184-198) give a range of 22 to 29 µs for a hydrogen ignition delay with uncertain rate constants,
  with 6 species, 8 reactions and the energy equation. It is computed by interpolation between ordinary numerical solutions; we saw no proved error bound.
- **Argument of section 2:** Eijgenraam (1981) describes two earlier methods that start from an approximate solution. Hunger (1971) solves a linear interval system for the error. Marcowitz (1973) solves paired differential inequalities, two per equation;
  this is the closer one to ours. We read neither, only Eijgenraam. Logarithmic norms, as in a) of section 3, go back to Dahlquist (1959; not read). Scott and Barton (2010) have componentwise bounds for kinetics with invariants.
- **Moving frame:** Lohner's method renews orthogonal coordinates at each step. Neumaier (1993) allows a transformation that varies in time, and Fazal and Neumaier (2013) compute one, for up to 3
  variables. A frame with Q' = QK that keeps the matrix triangular is the continuous QR method, used without error bounds of this kind as far as we saw (Dieci and Van Vleck 1999; abstract only). We did not find a continuous triangular frame with componentwise bounds.
- **Separate checker:** Qian and Platzer (arXiv:2611.25303) check traces from untrusted tools, for polynomial right-hand sides with up to 7 variables.
- **Crossing time:** CAPD (arXiv:2010.07097) proves the times at which a solution crosses a section.

We found no published run of a validated integrator on a combustion mechanism, so we ran CAPD on our hydrogen case. **It reaches the crossing** in double precision, in about 10 CPU s, and its interval contains ours. A run with 100 bits at order 30 crosses too, and its interval lies inside ours. On methane two runs, with settings fixed in advance, did not reach the crossing: the enclosure of T passed 10 K first. This neither confirms nor contradicts our methane certificates, and says nothing about other settings. Details and limits are in [the note](prior-art-ignition.md#result-of-the-counted-runs).

## 7. Verdict

| Question | Answer | Basis |
|---|---|---|
| Hydrogen/air at 1 atm, one mechanism, one NASA range | **Go** at the two temperatures tried | Proved intervals at 1100 and 1200 K, checked in 12 s. No other mechanism of this size was tried |
| Methane with bound b) and our explicit Taylor code | **No-go** on cost | Growth 1.8e33 against 354, floating point; about 40 digits and 26 CPU days estimated. Bound b) with a collocation solution at a tolerance of about 1e-40 was not tried |
| Methane with bound c) | **Go**: proved for one mixture and temperature at two pressures, 1 and 10 atm | Certificates accepted by `check_frame.py` in 73 and 66 CPU minutes: at 1 atm after a repair of how it proposes w, at 10 atm on the first run with nothing changed |
| Methane with bound c), other cases | **Go**: the whole mechanism at 1800 K and 1 atm, and the mechanism without 120 and without 106 reactions at 1500 K (1 and 10 atm) and at 1800 K (1 atm) | Certificates accepted by `check_frame.py` in 22 to 47 CPU minutes ([reduction-error.md, section 4](reduction-error.md#4-certificates-and-verdicts) and [section 7](reduction-error.md#7-the-n-rule-alone-certificates-and-verdicts)) |

- **Proved**, given the trusted code: the intervals of section 4, for hydrogen and for the two methane cases, checked again after the repair of the reader named at the top; and the seven methane intervals of reduction-error.md ([four](reduction-error.md#4-certificates-and-verdicts) and [three](reduction-error.md#7-the-n-rule-alone-certificates-and-verdicts)). For methane the trusted code includes `check_frame.py`, which a second engine has attacked.
- **Tested:** f and J against Cantera and differences, for hydrogen and for GRI-Mech 3.0 (on the path, f at two more states with every species, and each of the 325 reactions alone at three temperatures), J against the derivative of f modulo a large prime ([ignition-model.md, section 1.10](ignition-model.md#110-j-is-the-derivative-of-f)), the small system against quadrature, rejection of damaged certificates.
- **Enclosed**, but not a proof: the matrices behind the second table on c) in section 5, those around the new x(t), and the defect of the new x(t).
- **Measured without proof:** the longer decimals of the other delays in section 5, the comparison of bound and tube, all growth factors, the timings, exp(71 r), the Cantera errors.
- **Estimated:** the costs in section 5 for the two methane mechanisms.
- **Conjectured:** nothing here. An earlier version conjectured that such a checker would close for methane at a similar cost; it does.

For hydrogen one mechanism, one mixture, one pressure and two temperatures were tried, for methane one mixture and one mechanism, whole and with 120 or 106 reactions left out, at 1500 K with two pressures and at 1800 K with one. These few cases do not show that it works for others. Near the explosion limits the growth can be much larger, and we have not looked.

## 8. Commands

    uv run python experiments/vign1/growth.py --t0 1100
    uv run python experiments/vign1/boxes.py
    uv run python experiments/vign1/scaling.py gri30 --steps 600
    uv run python experiments/vign1/frames.py gri30     # also h2 and gri30-c2; 17 minutes the first time, on a busy machine
    uv run python experiments/vign1/enclose.py gri30 --all --parts 8 --nodes 32    # about 1.6 CPU hours; --nodes 0: first row
    uv run python experiments/vign1/collocation.py gri30    # also h2, gri30-c2; --degree 16 --tolerance 1e-22
    uv run python experiments/vign1/closing.py gri30    # 1.4 CPU hours together with the line before, 2 processes
    uv run python experiments/vign1/certify.py gri30 out/gri30.json    # 89 CPU minutes, 23.37 MB
    uv run python experiments/vign1/check_frame.py out/gri30.json cache/grimech30.dat cache/thermo30.dat --jobs 2    # 78 CPU minutes
    uv run python experiments/vign1/certify.py gri30-10atm out/gri30-10atm.json    # 107 CPU minutes, 21.48 MB
    uv run python experiments/vign1/check_frame.py out/gri30-10atm.json cache/grimech30.dat cache/thermo30.dat --jobs 2    # 66 CPU minutes
    uv run python experiments/vign1/certify.py gri30-1800K out/gri30-1800K.json    # 68 CPU minutes, 20.73 MB
    uv run python experiments/vign1/check_frame.py out/gri30-1800K.json cache/grimech30.dat cache/thermo30.dat    # 47 CPU minutes
    uv run python experiments/vign1/certify.py gri30-c2 out/gri30-c2.json    # reduced; also gri30-c2-10atm, gri30-c2-1800K; 57, 44, 32 CPU minutes
    uv run python experiments/vign1/check_frame.py out/gri30-c2.json cache/grimech30.dat cache/thermo30.dat    # the same for the other two; 40, 31, 22 CPU minutes
    uv run python experiments/vign1/certify.py gri30-no-n out/gri30-no-n.json    # without the N reactions; also gri30-no-n-10atm, gri30-no-n-1800K; 63, 41, 29 CPU minutes
    uv run python experiments/vign1/check_frame.py out/gri30-no-n.json cache/grimech30.dat cache/thermo30.dat    # the same for the other two; 47, 28, 27 CPU minutes
    uv run python experiments/vign1/reduction_error.py REDUCED.txt FULL.txt    # two outputs of check_frame.py; seconds
    uv run python experiments/vign1/reduction_run.py    # gri30-1800K and the three gri30-c2 certificates, their checks and the three verdicts, one after the other
    uv run python experiments/vign1/reduction_run.py --rule N    # the same for the three gri30-no-n certificates
    uv run python experiments/vign1/closing.py gri30-10atm    # 3 minutes after certify.py, whose stored results it reads
    uv run python experiments/vign1/check_frame.py experiments/vign1/certificates/hydrogen-1100K.json cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt
    uv run python experiments/vign1/attack_cantera.py out/gri30.json    # f and J against Cantera; without a file: hydrogen
    uv run python experiments/vign1/stored.py store out/gri30.json gri30    # diagnosis only: keeps the enclosures, then `march` repeats the rest
    uv run python experiments/vign1/search.py out/h2.json
    uv run python experiments/vign1/check.py out/h2.json cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt
    uv run python experiments/vign1/compare.py out/h2.json
    uv run python experiments/vign1/compare.py gri30 1.10020155838986887e-3
    uv run python experiments/vign1/compare.py gri30-10atm 1.72156346870215747409084e-04

The 16-node row is from an earlier `enclose.py` (commit "[Ignition] Let the frame follow the fitted solution"), before the second shortening; `--nodes 16` now shortens as well.

"Wide" is `--tolerance 1e-12 --degree 24 --bits 60 --order 16 --growth-step 0.2`. "Cheap" is `--tolerance 1e-9 --degree 12 --bits 60
--order 12 --growth-step 0.4 --kelvin-step 8 --box 0.01`. The certificates of `search.py` (about 0.4 MB) are not committed; the search makes them again.
