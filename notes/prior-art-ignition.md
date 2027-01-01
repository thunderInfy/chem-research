# Prior art: proved bounds on an ignition delay

Searched and read on 2026-12-30, to test the sentence "we found no precedent in what we read" in
[validated-ignition.md](validated-ignition.md). "Not found" below means not found in the sources and searches listed here. It does not mean
nobody has done it. Several important sources could not be read; they are listed under [Not read](#not-read).

## Answers

**We found no source that does the whole thing:** a proved interval for the ignition delay of a detailed combustion mechanism with its temperature
equation. **But the old sentence was too generous to us.** Each part of the method is known in some form, and the application has a close neighbour:

- **Interval ignition delays for hydrogen exist, without a proof.** Morozov, Reviznikov and Gidaspov [1] give "an uncertainty in the ignition delay time between 22 and 29 µs"
  (p. 188) for H2/O2 at 1200 K, constant volume and constant internal energy, with 6 species, 8 reactions and three uncertain rate constants. It is
  the same kind of reactor as ours. Their ranges come from interpolating between ordinary numerical solutions. The paper says the algorithm "has a theoretical justification" (p. 185), but in it we saw no bound on the errors of integration, interpolation or rounding.
- **The argument of our section 2 is old.** Bounding the distance to an approximate solution by a system of differential inequalities, two for each
  equation, is the method of Marcowitz (1973), as Eijgenraam describes it [2, p. 2]. We have not read Marcowitz.
- **A coordinate change that follows the solution is known too**, in theory from Neumaier [3] and computed, for up to 3 variables, by Fazal and Neumaier [4].

What is left, not found in what we read: these parts together, on a mechanism of this size with a temperature equation, with a proved first crossing time and the printed mechanism files as input.

## What is new in ours, if anything?

| Part of our method | Known since | What we did not find |
|---|---|---|
| Approximate solution plus componentwise differential inequalities | **Known.** Hunger (1971) "first computes an approximate solution and then solves a linear interval differential system for the error function"; Marcowitz (1973, 1975) "also starts with an approximate solution", then "a system of non-linear differential inequalities is solved" with twice as many inequalities as equations. Both as described in [2], p. 2. In a norm: Neumaier 1993 [3], Theorem 3.5, pp. 14–15. ValEncIA-IVP [32] also puts guaranteed bounds on the error of a non-verified approximate solution | Its use on combustion kinetics |
| Componentwise bounds for kinetics, with conserved quantities | **Known.** Scott and Barton 2010 [5]: "time-varying, component-wise bounds on the solutions" (abstract), with affine reaction invariants. Tulsyan and Barton 2017 [7] | A case with detailed combustion kinetics |
| Moving frame that makes the Jacobian upper triangular | **The parts are known.** QR coordinates renewed at each step: Lohner, as described in [8], [9] and [10]. A differentiable S(t) in the bound: Neumaier 1993 [3], who then takes S constant on each step ("there is no point in keeping S variable", section 4.8, p. 24). A computed U(t) that solves a differential equation: Fazal and Neumaier [4], eq. (19), with an ellipsoid and not a triangular form. The continuous equation Q' = QK is used without error bounds for Lyapunov exponents and boundary value problems (we saw titles only), and for the orthonormal factor of a fundamental solution matrix by Dieci and Van Vleck [33] (abstract only) | A continuous triangular frame together with componentwise bounds in a proof |
| Small separate checker for a certificate from an untrusted search | **Known.** Qian and Platzer 2026 [11] check traces from Ariadne, Flow\* and JuliaReach in Lean 4 and KeYmaera X. Their right-hand sides are polynomial, with at most 7 variables. Their checker is formally verified, ours is not. Immler [12] instead verifies the solver itself | A checker for right-hand sides with exp and log, or for a crossing time |
| Input exactly as printed | **Known in part.** Rational coefficients are part of the problem statement in [11] (Definition 1, p. 5). VNODE-LP encloses decimals such as 0.1 in intervals ([9], p. 3) | A solver that reads a printed mechanism file and binds the result to its hash |
| Proved time of an event | **Known.** Return times and section crossings in CAPD [13]; formally verified Poincaré maps in [12] | The event "T reaches T0 + 400 K" in a kinetics model |
| Implicit collocation (Radau) | **Known, and inside the proof itself:** DynIbex [14] has validated Radau IIA and Lobatto methods. We use collocation only for the untrusted search | – |
| Exact elimination of elements and energy | **Known for species** as reaction invariants [5]. In [1] the temperature comes from constant internal energy, solved numerically | – |

**In one sentence:** the result was not found elsewhere; the method is a combination of known parts, and we should call it that.

## Why do existing validated integrators struggle with such systems?

We found no published run of a validated integrator on a combustion mechanism. Our own run of CAPD on hydrogen **succeeded** ([below](#capd-on-the-hydrogen-case)), so "struggle" is not true of every such system. On methane our two runs of CAPD from t = 0, with settings fixed in advance, **did not reach the crossing**: the enclosure of T passed 10 K before it ([result](#result-of-the-counted-runs)). That holds for these settings. **We cannot say that CAPD or another tool fails on larger mechanisms.** What there is:

**The step size stays limited, also for implicit formulas**

- *Stated in [3], p. 2:* Lohner's and Eijgenraam's methods "use initial bounds related to explicit ODE methods like Euler's, and thus have severe step size restrictions for stiff systems".
- *Stated in [8], conclusions:* "an interval version of a scheme suitable for stiff problems in traditional numerical methods may still have a restriction on the stepsize". The abstract gives the
  reason: one needs "not only a stable formula for advancing the step, but also a stable associated formula for the truncation error".
- *Stated in [15], numerical tests:* the step "is limited mainly by the possibility of finding a rough enclosure over the time step", and "construction of a general rigorous stiff ODE solver without extra
  knowledge of the system is a challenge". The authors name strongly dissipative infinite-dimensional systems as exceptions, where the structure is used.
- *Stated in [9], section 3.11, p. 38–39:* "In general, VNODE-LP works well on non-stiff and mildly stiff problems." For the Van der Pol equation to t = 200, μ = 10, 100, 1000 and 10 000 take 2377, 11 697, 126 459 and 1 180 844 steps, and 2.4 to 1173 s.
- *Stated in [16], p. 90 and 93:* a test set with up to 28 variables calls "the high stiffness of some instances" a challenge for finding a step size that finishes in the time allowed.
- *Measured by us (validated-ignition, section 5):* explicit Taylor steps for GRI-Mech 3.0 are about 2e-8 s, set by the fastest reaction. That means about 47 000 pieces and an estimated 39 hours. Not limited by stiffness, 353 subintervals are enough.

**The bounds grow faster than the errors**

- *Stated in [5], introduction:* differential inequalities "provide extremely conservative bounds for ODEs which do not satisfy restrictive monotonicity assumptions", and "chemical kinetics models nearly always violate these assumptions".
- *Stated in [3], p. 27:* "'mixing' due to strongly changing eigensystems may cause much overestimation, which is hard to avoid".
- *Measured by us (section 3):* for GRI-Mech 3.0 a true error grows by 354, componentwise bounds in fixed coordinates by 1.8e33, and in moving orthogonal coordinates by 817 at best.
- *Measured by us (section 5):* coordinates held constant during a step give 5e45, eigenvectors 2e16, and a frame that follows exactly 3400.

**The two together**

- *Our reasoning, tested only by [two runs of one tool](#result-of-the-counted-runs):* a general integrator takes a new enclosure in every step. Many small steps then cost time and add wrapping, and large steps need the frame to turn inside the step. We avoid the first by
  proposing the solution with an implicit method and checking only a residual. We avoid the second with a frame that is a polynomial in time.
- *Our reasoning, not tested:* uncertain rate constants would be much harder for us than for the methods in [1] and [5]. Our tube must be thin: a relative width of 1e-5 in J already costs a factor of 450 (measured, section 5).

**Even three species are work.** The Robertson problem in the ARCH-COMP reports [17] has 3 variables, no temperature and t = 40. The table has the tools' times in seconds for (β, γ) = (1e2, 1e3) / (1e3, 1e5) / (1e3, 1e7). Machines and settings differ between tools and years.

| Year | Ariadne | CORA | DynIbex | JuliaReach | Others |
|---|---|---|---|---|---|
| 2023 | 49 / 253 / 464 | 159 / 356 / 856 | 744 / 4115 / 6861 | 77 / 1110 / 4413 | Verse 7.8 / 8.6 / 8.3; KeYmaera X 0.3 |
| 2024 | 56 / 298 / 519 | 90 / 410 / 1848 | 808 / 4591 / 7413 | 146 / 1745 / 6445 | |
| 2025 | 110 / 483 / 612 | 138 / 224 / 321 | 522 / 4729 / 6287 | 69 / 911 / 3810 | KeYmaera X 0.5 |
| 2026 | 111 / 450 / 594 | 151 / 239 / 310 | 831 / 5589 / 6432 | 25 / 92 / 217 | KeYmaera X 0.2 |

In 2026 the four numerical tools took 10 000 to 320 181 steps. What is compared is the width of x + y + z at the end, which is conserved exactly. KeYmaera X proves that symbolically, so its time is not comparable.

## CAPD on the hydrogen case

### Rules, fixed before the first run on the full problem

Written and committed on 2026-12-30, before CAPD had integrated the hydrogen equations. We had built CAPD, read its documentation and written the export.

- **Case.** Hydrogen as in section 1 of [validated-ignition.md](validated-ignition.md): H2 : O2 : N2 = 2 : 1 : 3.76, 1100 K, 101325 Pa, all radicals exactly 0, target T0 + 400 K, the same files and constants.
- **Tool.** CAPD 6.1.0, commit 99f53fd7a6fb9087c9f83f7e1ce15c2fbcc138bb, GPL-3.0, kept outside this repo.
- **Budget.** 60 CPU minutes per configuration, one process. Six configurations: double precision with orders 10, 20, 30 and 100 bits with orders 20, 30, 40. CAPD's documentation, as far as we read it, recommends no other orders; its examples use 20 and 30.
- **Seventh run.** The best of the six again, with each concentration divided by the power of 2 nearest its maximum on the path. "Best" is the narrowest interval, or the latest time reached if none crosses.
- **Success.** CAPD returns a finite interval for the crossing time and reports the first crossing.
- **Record for a failure.** Time reached, steps, last step, width of each variable, and what ended the run.

Choices we made from the documentation and the code, also before the first run:

| Choice | Reason |
|---|---|
| Time in units of 2^-20 s, exactly | The step control has a default smallest step of 2^-20 in the time unit of the equations. In seconds that is 9.5e-7 s, about as long as one step of our own method, so the default could stop a run that is otherwise fine |
| Set type `C0Rect2Set` | The documentation says "in general it is the best choice for integration of ODE's especially when the eigenvalues are of a different magnitude" (`dynset.dox`) |
| Tolerances and step control at CAPD's defaults | We have no better knowledge. The tolerance is relative to the largest variable, which is T |
| In double precision, falloff terms below exp(−10^4) are left out | Two reactions have T\*\*\* = 1e-30 and T\*\* = 1e100, so their terms are about exp(−1e33) and exp(−1e97). Double precision encloses them in [0, 5e-324], and Taylor coefficients then multiply that by about 1e30 per order. So the double runs concern a slightly different equation, and CAPD does not prove what the difference does. The 100-bit runs keep every term |

Each configuration first runs step by step with a log and then, from the start, with CAPD's own `PoincareMap`. The CPU budget covers both.

**What CAPD says about "first".** `BasicPoincareMap.h`: "For given Dynamical System and section it computes first return map", and "@returns P(v) - first intersection of the trajectory of v with Poincare section." In the code (`PoincareMap_templateMembers.h`) it checks each step whose enclosure touches the section,
and throws "possible nontransversal return to the section" if the flow might not cross transversally there. We rely on this and did not verify the code.

### Results

**CAPD reached the crossing in all four double precision runs we finished, and each interval contains ours. The three runs with 100 bits did not fit into the time of these rules. One of them, started again later with a larger budget, crossed too, see below.** Proved by CAPD, assuming that CAPD and our export are right. We did not check CAPD's code, so we give it no VERIFIED.

Ours, for comparison: [7.8290331879886e-05, 7.8290331879888e-05] s.

| Precision, order | Interval for the crossing, s | Width, s | Steps | CPU s: logged run / Poincaré map |
|---|---|---|---|---|
| double, 10 | [7.82903318766e-05, 7.82903318831e-05] | 6.4e-15 | 2079 | 12.1 / 10.6 |
| double, 20 | [7.829033187906e-05, 7.829033188071e-05] | 1.6e-15 | 416 | 7.9 / 7.9 |
| double, 30 | [7.829033187923e-05, 7.829033188054e-05] | 1.3e-15 | 252 | 10.2 / 10.4 |
| double, 30, rescaled (seventh run) | [7.829033187926e-05, 7.829033188051e-05] | 1.2e-15 | 230 | 8.0 / 10.5 |
| 100 bits, 20 | not run | | | |
| 100 bits, 30 | not finished: we stopped it after a few steps | | | about 2 per step |
| 100 bits, 40 | not run | | | |

**What is missing.** (Written on 2026-12-30.) The runs with 100 bits did not fit into our time, on a machine shared with other work. CAPD did not fail in them: order 30 was in its first steps, all accepted, when we stopped it. A step cost about 2 CPU s. If order 30 needs at least as many steps as in double precision, one pass takes 500 CPU s or more. The tolerance is 1e-33 instead of 1e-18, so we expect about three times as many steps, and then the two passes come near the limit of 60 CPU minutes (an estimate). We therefore chose the seventh run as the best of the three finished runs, not of six as the rule says. A 100-bit run that crossed would probably have been narrower.

**Added later, with a larger budget: 100 bits, order 30.** On 2026-12-30, after the results above were known, we started this configuration again with 180 CPU minutes instead of 60 and the same settings otherwise. The crossing is computed from the set reached just before it, not from the start, which saves the second pass. So this run is outside the rules above, whatever comes out.

It crossed on 2026-12-31: 639 steps in 1383 CPU s, 2.2 per step, and 69 CPU s for the crossing, so 24 of the 180 CPU minutes. The interval is [7.82903318798869796546422468e-05, 7.82903318798869796546422509e-05] s, 4.0e-30 s wide. At the last step before the crossing the enclosure of T was 7.7e-22 K wide. This run keeps every falloff term, so it is for the same equation as ours. Our certificate gives [7.82903318798869796546342e-05, 7.82903318798869796546503e-05] s, 1.6e-26 s wide, in about 70 CPU s; CAPD's interval lies inside it. We did not try to make ours as narrow as possible, so the widths do not compare the two methods.

**Skipped.** The rules above may have called for the rescaled seventh run with 100 bits. We did not make it and do not plan to, nor the 100-bit runs with orders 20 and 40.

So the four runs of these rules are for the slightly different equation, with the falloff terms below exp(−10^4) left out. Only the 100-bit run added later is for the full equation.

Ends are rounded outward. The steps are those of the logged run, which goes on to the first step end above the target. None of the four finished runs threw an exception or came near the limit of 60 CPU minutes. Widths of the enclosures at the end of the logged run:

| Run | T, K | H | O | OH | HO2 | H2O2, all mol/cm³ |
|---|---|---|---|---|---|---|
| double, 10 | 1.3e-6 | 2.5e-15 | 6.2e-16 | 5.6e-16 | 1.5e-18 | 8.9e-19 |
| double, 20 | 3.3e-7 | 6.3e-16 | 1.6e-16 | 1.4e-16 | 3.8e-19 | 2.0e-19 |
| double, 30 | 2.6e-7 | 4.8e-16 | 1.2e-16 | 1.1e-16 | 2.9e-19 | 1.4e-19 |
| double, 30, rescaled | 2.5e-7 | 4.6e-16 | 1.1e-16 | 1.0e-16 | 2.8e-19 | 1.4e-19 |

Length of a step in µs, just after the time named:

| Run | 10 µs | 30 µs | 50 µs | 70 µs | last |
|---|---|---|---|---|---|
| double, 10 | 0.115 | 0.075 | 0.050 | 0.025 | 0.0030 |
| double, 20 | 0.48 | 0.40 | 0.28 | 0.13 | 0.016 |
| double, 30 | 0.92 | 0.72 | 0.48 | 0.22 | 0.027 |
| double, 30, rescaled | 0.92 | 0.72 | 0.48 | 0.22 | 0.027 |

Rescaling changed little. It saves about 20 short steps at the start, where the radicals grow from 0 (first step 1.3e-2 µs instead of 1.5e-9 µs); after that the step lengths agree, and the final widths agree to about 10 %.

**Is this an independent check of our interval?** It checks the integration, not the equations; those come from us in both. The integrator, the arithmetic and the bound on the error are other people's, and the method differs. For the equations we derived the export from section 1 of the other note, but we knew `reactor.py` when we did, and we use the same mechanism files. A wrong equation in section 1 would be in both.

### How it was built and checked

- **Build.** From the tarball of the commit above (SHA-256 of our download e93fcc95d2891ac7fd27874facbdef0d6ed5bbc403733f8e3ba9099bb7603c1a), GCC 13.3.0, release mode, FILIB intervals, `-O3 -O2 -DNDEBUG -std=gnu++17 -frounding-math`. For 100 bits we compiled only the parts of CAPD that the run needs, with GMP 10.5.0 and MPFR 6.2.2 as shipped in the gmpy2 2.3.2 wheel, and let the linker drop unused code.
- **Export.** `capd_export.py` writes the C++ function, `capd_run.cpp` runs it, `capd_compare.py` compares and summarises. Decimals that a double cannot hold exactly become quotients of integers, evaluated as intervals.
- **A stiff problem with a known answer.** y' = −1000 (y − sin t) + cos t with y(0) = 0 has the solution y = sin t. For the crossing of sin t = 1/2 at π/6, orders 10, 20 and 30 in double precision give intervals that contain π/6, of widths 5.4e-13, 6.6e-14 and 2.6e-14. With the section on y itself, order 20 stopped with "possible nontransversal return to the section": the enclosure of y over one step was too wide to decide the sign of y'. The documentation recommends sections "locally orthogonal to the vector field" (`poincare.dox`), and y = 1/2 is not close to that.
- **Right-hand side.** At 20 states, 12 on the path and 8 off it, CAPD's interval for each of the 6 components contains the value of `reactor.py`: no component is outside, in double precision (largest relative width 5.4e-11), rescaled in double precision (5.4e-11), or with 100 bits and every falloff term (1.2e-25).

### What limits it

Not the enclosure on this case: no finished run lost control of its widths or met the smallest step. The steps are short because of the tolerance, as far as we can tell. In the induction phase they double from order 20 to order 30, which is what a step chosen from the last Taylor term gives at a tolerance of 1e-18. We did not isolate the cause.

Our own explicit Taylor steps (degree 24, tolerance 1e-16) are longer: about 1.8 µs in the induction phase and 0.26 µs at 77.3 µs, 59 in total. CAPD needs 4 to 35 times as many in double precision, but each is much cheaper: a run to the crossing takes 8 to 12 CPU s, against 11.5 s for our solution and 12 s for our bounds, which are in Python. Our interval is narrower, because we compute with 160 bits.

So hydrogen does not separate the methods. The reasons above for expecting trouble (many small steps, growth of the bounds) concern larger mechanisms, and one run on a small one does not test them. (Added 2027-01-01: on methane the bounds did grow too wide, [with the settings we had fixed](#result-of-the-counted-runs).)

### Methane: an estimate, not a run

*Remark of 2026-12-31: this estimate was made before CAPD had integrated any methane equation. It stays until a counted run gives a measurement. The section [CAPD on methane](#capd-on-methane) has the pilot, which measured the cost of a step, and the rules of the counted runs. The settings there differ from the order 20 assumed here.*

*Remark of 2027-01-01: the counted runs gave no cost of a crossing, because neither crossed. The estimate holds only "if the enclosure stays narrow", and with the settings of those runs it did not: the run with 48 variables ended after 8.5 CPU hours at 82 % of the delay, with T 10 K wide. So the estimate is neither confirmed nor refuted, and should not be quoted as what CAPD needs for methane.*

For the 48 variables of GRI-Mech 3.0 we estimate **between about 10 and 400 CPU hours per crossing** in double precision at order 20, if the enclosure stays narrow. We do not know whether it would.

- *Steps:* our explicit Taylor estimate is 47 000 pieces, uncertain by a factor of 2. CAPD at order 20 took 7 times our number of pieces on hydrogen; where stiffness limits the step the factor may be nearer 1. That gives 47 000 to 330 000 steps.
- *Cost of a step:* 19 ms on hydrogen at order 20. One of our Taylor pieces costs 30 times more for GRI-Mech 3.0 than for hydrogen. CAPD also carries a derivative in every direction, 8 times as many as for hydrogen, so the factor is somewhere from 30 to 240, or 0.6 to 4.5 s.

Memory, compile time and the growth of the widths are not in the estimate.

### Limits of this test

The hydrogen test is one tool on one mechanism at one temperature. It says that CAPD copes with our hydrogen case, and nothing about other tools or larger mechanisms. We are not experts in CAPD: its authors might choose better settings.

We did not try VNODE-LP, our second choice. It takes a C++ template, needs an interval library, and encloses the state at a given time. The crossing would take two runs, to a and to b, and a proof that T stays below the target before a.

## CAPD on methane

**With these settings, fixed in advance, CAPD did not reach the crossing, with 48 variables or with 29.** In both runs the enclosure of T became wider than 10 K first, at 82 % and at 99 % of the delay ([result](#result-of-the-counted-runs), 2027-01-01). This says nothing about other settings, other versions or CAPD in general; we are not experts in it. It neither confirms nor contradicts our methane certificate.

This section has a pilot, the rules of two counted runs, what we expected from them, and the result. The rules, the table and the expectation were committed on 2026-12-31 before the first counted run started. They have not been changed since; remarks added later have a date.

Why we do this: for hydrogen CAPD is about as cheap as our method, and for methane we had only an estimate. If CAPD does methane too, we drop the claim that methane needs our method, and keep the certified delay. (Added 2027-01-01: it did not with these settings. That does not show that methane needs our method: other settings or other tools may do it.)

### The two cases

| | First case | Second case |
|---|---|---|
| Mechanism | GRI-Mech 3.0 as printed | GRI-Mech 3.0 without the reactions of N and of C3 species |
| Variables (T and species) | 48 | 29 |
| Mixture and start | CH4 : O2 : N2 = 1 : 2 : 7.52, 1500 K, 101325 Pa, all other species exactly 0 | the same |
| Target | T0 + 400 K | the same |
| Delay we compare with | [1.10020155838986887224850e-03, 1.10020155838986887224882e-03] s, proved with our method: 89 CPU min for `certify.py`, 73 to 78 for `check_frame.py` | about 1.0984e-3 s, computed, not proved. Added 2027-01-01: since 2026-12-31 07:05 UTC it is proved with our method, [1.09843119412353263692494e-03, 1.09843119412353263692534e-03] s ([log](../experiments/vign1/records/methane-1atm-reduced.log)) |

The second case is easier. It is there to show how the cost depends on the size, and to have an answer if the first case does not finish.

### The pilot

**What it was for.** Choosing the settings. It is limited to 6 CPU hours for everything, stopped and failed runs included, and used 3.7 CPU hours up to the commit of the rules: 3.50 h in 171 runs on methane (one of them was stopped before its first log line and counts as 0), 0.23 h for the 100-bit hydrogen run, which is still going, and 0.01 h in two small trials on hydrogen. The four finished hydrogen runs of the section above (0.02 h) are not in it, and neither are builds, tests of the export and the floating-point model. We take the largest CPU time in each log; what a stopped run did after its last log line is missing. (Added 2027-01-01: the 100-bit hydrogen run has [crossed](#capd-on-the-hydrogen-case) and took 0.40 h in all, which makes 3.9 h.)

**No pilot run is a result about the full problem.** Most start from a point on the computed path, so all width collected before that point is missing. Places on the path are given in percent of a clock that runs half with time and half with temperature: 45 % is about 0.90 ms, 60 % about 1.04 ms, 75 % about 1.08 ms, and the crossing is at 1.10 ms.

**How to read the table.** A time unit is 2^-20 s, about 0.95 µs, and the crossing is at 1153.6 units for 48 variables and 1151.8 for 29. "maximum" means that each species is counted in units of the power of 2 near its largest amount on the path; "/2^10" means units 1024 times finer; "T − T0" means that the first variable is T − T0 instead of T. The tolerance is CAPD's absolute and relative tolerance, equal unless two numbers are given. CPU s per time unit is the cost of a step over the length of the last step.

**CPU times in the table are upper values.** Almost all runs were made on a shared machine with 4 CPUs while up to ten processes were running, and we did not record the load for each run. The row marked with a star is the measurement of the chosen settings from t = 0; its load is given below. We did not find a quiet time for it either.

Runs of at least 60 CPU s, one by one:

| Variables | Unit of a species | Start | Order | Tolerance | Steps | Time units done | Step, first and last | CPU s per step | CPU s per time unit | Width of T, K | End |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 48 | maximum | 75 % | 4 | 1e-10 | 23681 | 19 | 0.0013, 0.00024 | 0.046 | 1.9e+02 | 0.29 | crossed |
| 48 | maximum | 75 % | 8 | 1e-12 | 10095 | 19 | 0.0022, 0.0015 | 0.14 | 99 | 0.0005 | crossed |
| 48 | maximum/2^10 | 75 % | 8 | 1e-10 | 1475 | 2.52 | 0.0017, 0.0016 | 0.14 | 87 | 1.7e-09 | stopped by us |
| 48 | maximum/2^10 | 75 % | 12 | 1e-12 | 1625 | 4.25 | 0.0027, 0.0026 | 0.27 | 1.1e+02 | 2.3e-09 | stopped by us |
| 48 \* | maximum/2^10, T - T0 | 0 % | 10 | 1e-07, rel 1e-13 | 1875 | 14 | 0.0051, 0.0078 | 0.19 | 25 | 2.1e-12 | stopped by us |
| 48 | maximum/2^10, T - T0 | 45 % | 10 | 1e-07, rel 1e-13 | 1850 | 8.58 | 0.0046, 0.0046 | 0.21 | 46 | 7.3e-11 | stopped by us |
| 48 | maximum/2^10, T - T0 | 75 % | 8 | 1e-06, rel 1e-13 | 925 | 1.92 | 0.0021, 0.0021 | 0.15 | 71 | 2.1e-10 | stopped by us |
| 48 | maximum/2^10, T - T0 | 75 % | 10 | 1e-07, rel 1e-13 | 1850 | 4.64 | 0.0026, 0.0024 | 0.21 | 87 | 9.4e-10 | stopped by us |
| 29 | maximum | 45 % | 4 | 1e-12 | 3945 | 17.9 | 0.0046, 0.0044 | 0.022 | 4.9 | 5.6e-07 | budget used |
| 29 | maximum | 45 % | 4 | 1e-10 | 27343 | 102 | 0.01, 0.00032 | 0.02 | 63 | 10 | T wider than 10 K |
| 29 | maximum | 45 % | 6 | 1e-12 | 1958 | 16.3 | 0.0083, 0.0083 | 0.043 | 5.2 | 3.1e-07 | budget used |
| 29 | maximum | 45 % | 8 | 1e-14 | 1231 | 9.32 | 0.0076, 0.0076 | 0.069 | 9.1 | 1.9e-09 | budget used |
| 29 | maximum | 45 % | 8 | 1e-12 | 1293 | 16.1 | 0.013, 0.012 | 0.066 | 5.4 | 2.5e-07 | budget used |
| 29 | maximum | 45 % | 12 | 1e-14 | 629 | 9.52 | 0.015, 0.015 | 0.14 | 8.9 | 1.3e-09 | budget used |
| 29 | maximum | 45 % | 20 | 1e-18 | 271 | 5.55 | 0.021, 0.021 | 0.31 | 15 | 2.7e-10 | budget used |
| 29 | maximum | 75 % | 4 | 1e-10 | 3000 | 7.75 | 0.0028, 0.0023 | 0.02 | 8.8 | 0.00024 | stopped by us |
| 29 | maximum | 75 % | 8 | 1e-12 | 4140 | 18.9 | 0.0056, 0.0034 | 0.067 | 20 | 0.0084 | crossed |
| 29 | maximum/2^10 | 45 % | 8 | 1e-12 | 11325 | 62.3 | 0.0059, 0.0051 | 0.051 | 10 | 6.9e-08 | stopped by us |
| 29 | maximum/2^10 | 45 % | 12 | 1e-14 | 3075 | 26.7 | 0.0088, 0.0083 | 0.1 | 12 | 3.5e-09 | stopped by us |
| 29 | maximum/2^10 | 75 % | 8 | 1e-10 | 5340 | 18.9 | 0.0042, 0.0027 | 0.058 | 22 | 0.0015 | crossed |
| 29 | maximum/2^10 | 75 % | 12 | 1e-14 | 1325 | 6.22 | 0.0049, 0.0044 | 0.11 | 24 | 3.4e-09 | stopped by us |
| 29 | maximum/2^10 | 75 % | 12 | 1e-12 | 3149 | 18.9 | 0.0068, 0.0049 | 0.11 | 22 | 8.4e-06 | crossed |
| 29 | maximum/2^10, T - T0 | 0 % | 12 | 1e-09, rel 1e-13 | 2850 | 69.7 | 0.028, 0.022 | 0.097 | 4.3 | 2.7e-10 | stopped by us |
| 29 | maximum/2^10, T - T0 | 25 % | 12 | 1e-09, rel 1e-13 | 2925 | 45.7 | 0.016, 0.016 | 0.095 | 6.1 | 2.1e-10 | stopped by us |
| 29 | maximum/2^10, T - T0 | 45 % | 12 | 1e-12 | 7450 | 82.2 | 0.012, 0.01 | 0.1 | 10 | 1.1e-07 | stopped by us |
| 29 | maximum/2^10, T - T0 | 60 % | 12 | 1e-09, rel 1e-13, set=fixed2 | 1150 | 9.92 | 0.0088, 0.0083 | 0.096 | 12 | 4.4e-10 | stopped by us |
| 29 | maximum/2^10, T - T0 | 60 % | 12 | 1e-09, rel 1e-13 | 8960 | 63.2 | 0.0088, 0.0046 | 0.13 | 28 | 3.8e-05 | crossed |
| 29 | maximum/2^10, T - T0 | 60 % | 12 | 1e-09, rel 1e-13 | 3575 | 29.3 | 0.0088, 0.0076 | 0.1 | 13 | 1.9e-07 | stopped by us |
| 29 | maximum/2^10, T - T0 | 60 % | 12 | 1e-09, rel 1e-13, factor=1 | 775 | 6.8 | 0.0088, 0.0088 | 0.1 | 12 | 1.9e-10 | stopped by us |
| 29 | maximum/2^10, T - T0 | 60 % | 12 | 1e-09, rel 1e-13, factor=1e9 | 775 | 6.8 | 0.0088, 0.0088 | 0.1 | 12 | 1.9e-10 | stopped by us |
| 29 | maximum/2^10, T - T0 | 75 % | 12 | 1e-12 | 3264 | 18.9 | 0.0068, 0.0046 | 0.11 | 23 | 6.3e-06 | crossed |

Shorter trials, grouped by variables, units and start. The file [capd_pilot.md](../experiments/vign1/capd_pilot.md) has every configuration on a line of its own, the bad ones too; `capd_pilot.py` makes both tables from the logs.

| Variables | Unit of a species | Start | Trials | Orders | Tolerances | Other settings | CPU s per step | CPU s per time unit | Cheapest per time unit |
|---|---|---|---|---|---|---|---|---|---|
| 48 | maximum | 5 % | 1 | 4 | 1e-10 |  | 0.045 | 10 | order 4, 1e-10, width of T 5.4e-10 |
| 48 | maximum | 25 % | 1 | 4 | 1e-10 |  | 0.046 | 11 | order 4, 1e-10, width of T 7e-10 |
| 48 | maximum | 45 % | 44 | 3 to 30 | 1e-18 to 1e-06 | set=horect2, set=hotriple, set=intv2, set=pped2, set=triple, terms=2 | 0.029 to 1.5 | 8.8 to 1.9e+02 | order 3, 1e-08, width of T 1.1e-07 |
| 48 | maximum | 60 % | 1 | 4 | 1e-10 |  | 0.045 | 21 | order 4, 1e-10, width of T 8.4e-09 |
| 48 | maximum | 75 % | 4 | 3 to 6 | 1e-10 to 1e-08 |  | 0.03 to 0.092 | 13 to 38 | order 3, 1e-08, width of T 7.8e-06 |
| 48 | maximum | 90 % | 1 | 4 | 1e-10 |  | 0.043 | 51 | order 4, 1e-10, width of T 1e-08 |
| 48 | maximum, -march=native | 45 % | 1 | 4 | 1e-10 |  | 0.047 | 13 | order 4, 1e-10, width of T 4.5e-09 |
| 48 | maximum/2^10 | 5 % | 4 | 8 to 10 | 1e-13 to 1e-11 |  | 0.14 to 0.19 | 31 to 51 | order 8, 1e-11, width of T 1.2e-10 |
| 48 | maximum/2^10 | 45 % | 6 | 8 to 12 | 1e-14 to 1e-11 |  | 0.15 to 0.29 | 59 to 1e+02 | order 8, 1e-11, width of T 1e-10 |
| 48 | maximum/2^10 | 90 % | 6 | 8 to 12 | 1e-14 to 1e-11 |  | 0.14 to 0.38 | 1.6e+02 to 2.5e+02 | order 8, 1e-11, width of T 1.1e-10 |
| 48 | maximum/2^10, T - T0 | 0 % | 1 | 10 | 1e-07 |  | 0.21 | 29 | order 10, 1e-07, rel 1e-13, width of T 2.2e-13 |
| 48 | maximum/2^10, T - T0 | 5 % | 17 | 6 to 20 | 1e-10 to 1e-05 |  | 0.1 to 0.87 | 18 to 77 | order 6, 1e-05, rel 1e-13, width of T 1.5e-11 |
| 48 | maximum/2^10, T - T0 | 45 % | 18 | 6 to 20 | 1e-10 to 1e-05 |  | 0.11 to 0.7 | 25 to 98 | order 8, 1e-05, rel 1e-13, width of T 1.1e-11 |
| 48 | maximum/2^10, T - T0 | 75 % | 3 | 8 to 12 | 1e-12 to 1e-07 |  | 0.15 to 0.29 | 93 to 1.2e+02 | order 8, 1e-07, rel 1e-13, width of T 1.3e-11 |
| 29 | maximum | 5 % | 7 | 3 to 8 | 1e-12 to 1e-10 |  | 0.014 to 0.067 | 1.5 to 3.3 | order 3, 1e-12, width of T 7.9e-08 |
| 29 | maximum | 25 % | 1 | 4 | 1e-10 |  | 0.022 | 1.9 | order 4, 1e-10, width of T 8.2e-06 |
| 29 | maximum | 45 % | 3 | 4 | 1e-10 | set=fixed2, set=norm2 | 0.021 to 0.024 | 2 to 2.3 | order 4, 1e-10, set=fixed2, width of T 2.3e-05 |
| 29 | maximum | 60 % | 1 | 4 | 1e-10 |  | 0.022 | 4 | order 4, 1e-10, width of T 4.9e-06 |
| 29 | maximum | 75 % | 8 | 3 to 8 | 1e-12 to 1e-10 | set=norm2 | 0.021 to 0.068 | 7.2 to 42 | order 6, 1e-10, width of T 1.4e-06 |
| 29 | maximum | 90 % | 1 | 4 | 1e-10 |  | 0.021 | 12 | order 4, 1e-10, width of T 2.3e-06 |
| 29 | maximum/2^10 | 45 % | 8 | 8 to 20 | 1e-16 to 1e-11 |  | 0.053 to 0.3 | 7.6 to 16 | order 8, 1e-11, width of T 1.8e-10 |
| 29 | maximum/2^10 | 75 % | 1 | 12 | 1e-12 | set=triple | 0.11 | 17 | order 12, 1e-12, set=triple, width of T 5.7e-10 |
| 29 | maximum/2^10, T - T0 | 0 % | 1 | 12 | 1e-09 |  | 0.11 | 3.8 | order 12, 1e-09, rel 1e-13, width of T 1.2e-11 |

**What we read from it.**

- *Finer units and T − T0 keep the enclosure narrow.* From 75 % to the crossing, 29 variables at order 12 end with a width of T of 8.4e-6 K in finer units and 6.3e-6 K with T − T0 as well. In units of the maximum, order 8, it is 8.4e-3 K. With 48 variables in units of the maximum it is 0.29 K at order 4 and 5.0e-4 K at order 8. Order and tolerance matter too: in finer units order 8 with 1e-10 ends at 1.5e-3 K, so with 29 variables most of the gain may come from them and not from the units.
- *Low orders are cheap per step and wide.* Order 4 with tolerance 1e-10 in units of the maximum is the one bad run: from 45 % the enclosure of T passed 10 K after 102 time units, and the steps had become 30 times shorter.
- *Orders 8 to 12 cost about the same per time unit*, with an absolute tolerance of 1e-6 to 1e-9 in the finer units. Order 20 costs more.
- *Other set types and options changed little.* Tripletons, fixed columns and other factors for the reorganization gave the same widths or cost more, in short trials.
- *Most of the remaining growth comes from the width of the set itself, as far as we can tell.* With 29 variables from 60 %, the narrow set at the beginning collects 7e-10 K of final width per time unit. At that rate the crossing would have 5e-8 K; it has 3.8e-5 K. So the errors of the single steps are not the main part. Wrapping and the width of the Jacobian both can do this, and we did not separate them. We looked at how the set is stored, for 29 variables from 60 %: CAPD never fell back to the unit matrix for its frame. In CAPD's set x + C r0 + B r, new width collected in the part B r until CAPD moved it into C r0. That happened twice, and the width did not jump. The width of T grew from 4e-11 K to 3.8e-5 K in 61 time units. This run crossed, in 1165 CPU s with other processes on the machine.

**A model of the growth.** `capd_frame.py` follows only the frame and the rounding errors, in floating point. It proves nothing. From t = 0 it gives a final width of T of 2.7e-5 K for 48 variables and 2.8e-6 K for 29. From 60 %, where we can compare, CAPD's width was 2 times the model's after 10 time units and about 45 times at the crossing. The model leaves out the widths of the Jacobian and the reorganization of the set. (Added 2027-01-01: **the prediction was wrong**. CAPD's enclosure of T passed 10 K before the crossing in both cases, see [the comparison](#what-the-model-got-wrong).)

**The chosen settings from t = 0, 48 variables** (the row with a star). 1875 steps to t = 14.0, 360 CPU s, 0.19 CPU s per step. The step grew from 0.005 to 0.0076 in the first 330 steps and stayed between 0.0075 and 0.0079 after that. The width of T reached 2.1e-12 K and grew about in proportion to time. The load average was 9 to 15 on 4 CPUs, so the process got about half a CPU; the time on the clock will be longer than the CPU time. Between t = 14 and t = 945 we have no measurement for 48 variables with these settings. (Added 2027-01-01: now there is one, the [counted run](#result-of-the-counted-runs).)

### Rules of the counted runs, fixed before they start

- **Tool.** CAPD 6.1.0, the same commit and build as for hydrogen, double precision. Falloff terms below exp(−10^4) are left out, as in the double runs for hydrogen, so CAPD's answer is for that slightly different equation.
- **Start.** From t = 0 at the exact initial values, both cases. No state from the pilot is used.

| Setting | 48 variables | 29 variables | Why |
|---|---|---|---|
| Order | 10 | 12 | Among the cheapest per time unit; these are the settings we measured over long stretches |
| Absolute tolerance | 1e-7 | 1e-9 | In the finer units. Larger values saved little |
| Relative tolerance | 1e-13 | 1e-13 | So small that it does not choose the step |
| Units, first variable | largest amount / 2^10, T − T0 | the same | Narrowest in the pilot |
| Set type | `C0Rect2Set` | the same | No other type was better |
| Smallest step | 2^-40 time units | the same | CAPD's default 2^-20 is no limit by the mathematics |
| Budget | **24 CPU hours** | **12 CPU hours** | Fixed by us before the pilot was closed |

- **Order of the runs.** 48 variables first, then 29, one process.
- **A run ends** when it crosses; when CAPD throws an exception; when the step reaches the smallest step; when the enclosure of T is wider than 10 K; or when the budget is used up.
- **The crossing.** Step by step until just before the target, then CAPD's `PoincareMap` from the set reached there. For hydrogen we ran the map from the start; here that would double the cost.
- **A crash of the machine is not an outcome.** Then the run starts again from the beginning.
- **No second try with other settings.** If somebody makes one all the same, it is labelled "added later".
- **The budget is not raised**, however close the run is.

How we will read the outcomes:

| Outcome | What we will write |
|---|---|
| It crosses | CAPD handles this case. We give its interval and cost next to ours, and drop the claim that this case needs our method |
| The budget ends and the enclosure is still narrow | "Did not finish in 24 CPU hours, reached t = ...". Then what the rest would cost, from the measured cost and growth, labelled as an extrapolation. We do not say that CAPD fails |
| The enclosure grows past 10 K, CAPD throws, or the step gets too small | Where, which variable, how fast, and "with these settings". We are not experts in CAPD and say nothing about CAPD in general |

If CAPD's interval contains ours, that tests the integration only. The equations come from us in both. A CAPD result gets no VERIFIED, because we did not check CAPD's code.

### What we expect

*Remark of 2027-01-01: the widths and the last sentence, that both runs will cross, were wrong. The text below is as it was before the runs.*

Written before the runs. The steps are the sum over the path of the measured step lengths; where we have no measurement we interpolate.

| | 48 variables | 29 variables |
|---|---|---|
| Steps | about 216,000 (200,000 to 260,000) | about 80,000 (75,000 to 90,000) |
| CPU s per step | 0.19 to 0.21 | 0.10 to 0.13 |
| CPU hours | about 12 (11 to 15) | about 2.5 (2 to 3.5) |
| Final width of T, a guess | about 1e-3 K | about 1e-4 K |

The width is a guess: the model's final width times the factor of about 45 seen from 60 %, rounded to a power of ten. It could be wrong by a factor of 10 or more. The model starts from rounding errors only, so it says too little about the first part of the path: at t = 70 CAPD's width with 29 variables is 2.7e-10 K and the model's 1.1e-13 K. We therefore checked in floating point what the measured widths near t = 0, in the middle and at 75 % become at the target, without any further growth from the width of the set. For 48 variables every time unit adds 1e-9 to 2e-9 K, so about 2e-6 K over the whole path. For 29 variables it is 2.3e-8 K per time unit near the start and 4e-9 K at 25 %, so about 1e-5 K. Both are below the guesses in the table; we take the rest to be growth from the width of the set itself, late on the path. The larger widths of 29 variables near the start fit the longer steps there, but we did not test that.

Both estimates of the cost are below the budgets, and both widths are far below 10 K. So we expect both runs to cross.

### State of the counted runs

**Both have ended, the second on 2027-01-01 at 06:55 UTC** ([result](#result-of-the-counted-runs)). The rest of this part was written on 2026-12-31, while the first one was going.

Running since 2026-12-31 01:47:15 UTC, 48 variables first. The run with 29 variables starts by itself when the first one ends. The rules and the expectation above were committed before the start and have not been changed since.

    nice -n 10 bash capd_long.sh gri30-final gri30-c2-final counted

`capd_long.sh` is a copy of [the script in the repo](../experiments/vign1/capd_long.sh). The two programs are builds of `capd_run.cpp` with the headers from

    uv run python experiments/vign1/capd_export.py MODEL.h --case gri30 --scaled --finer 10 --shared --from-start

and the same with `--case gri30-c2`. Their SHA-256:

| Program | SHA-256 |
|---|---|
| `gri30-final` | aa62a4139a208bc4bf57cdf388acfb8c8da31bbcbafa35221f86c5e7864bb44c |
| `gri30-c2-final` | 9b5cc3271102010255cb6ce79d8bff80a108cb8bf1578aa74a6ac9ca28f36d0a |

The logs are `counted/gri30.log` and `counted/gri30-c2.log`, outside the repo. They have a line every 100 steps and end with the reason for the end and the exit code. To read one:

    uv run python experiments/vign1/capd_compare.py log counted/gri30.log --case gri30 --scaled --finer 10 --from-start --all

At 01:57 UTC the first run was at step 800, t = 5.7 of about 1153.6 time units, with 171 CPU s used, steps of 0.0078 units and an enclosure of T 8.3e-13 K wide. This is the same as in the pilot run with these settings. The machine is shared (load average about 9 on 4 CPUs at the start), so the run gets less than one CPU and will take longer on the clock than in CPU time.

### Result of the counted runs

Added on 2027-01-01. **Neither run crossed. Both ended by the rule "the enclosure of T is wider than 10 K"** (`STOP width of T`, exit code 3). No exception, no smallest step, no budget used up, and no second try.

| | 48 variables | 29 variables |
|---|---|---|
| Order, absolute and relative tolerance | 10, 1e-7, 1e-13 | 12, 1e-9, 1e-13 |
| Started and ended (UTC) | 2026-12-31 01:47:15 to 23:33:15 | 2026-12-31 23:33:15 to 2027-01-01 06:55:04 |
| Steps | 178,280 | 78,302 |
| Time reached | t = 945.912 units, 902.09 µs | t = 1142.563 units, 1089.63 µs |
| Share of the delay | 82.0 % of 1100.20 µs | 99.2 % of 1098.43 µs |
| CPU s, of the budget | 30,600 of 86,400 (35 %) | 8,263 of 43,200 (19 %) |
| CPU s per step | 0.172 | 0.106 |
| Last step | 0.000946 units, 0.90 ns | 0.001587 units, 1.5 ns |
| Lower end of T at the end | 1529.78 K | 1765.33 K |
| Largest relative width at the end | C, 6.75e6 | C, 167 |

The relative width is the width over the size of the middle. At the end the enclosures of 30 of the 47 species (4 of 28 in the other run) reach below zero, and the middle of C is close to zero. So this number says only that nothing is known about C any more.

Along the way, 48 variables:

| Step | t (units) | Step length | CPU s | T (K), lower end | Width of T (K) | Largest relative width |
|---|---|---|---|---|---|---|
| 1,000 | 7.26 | 0.00781 | 213 | 1499.99 | 1.1e-12 | NNH, 3.6e-6 |
| 20,000 | 148.18 | 0.00708 | 4,403 | 1499.96 | 4.0e-11 | NNH, 4.8e-7 |
| 50,000 | 353.91 | 0.00659 | 9,930 | 1500.98 | 6.8e-10 | NNH, 1.3e-7 |
| 80,000 | 545.26 | 0.00610 | 14,390 | 1504.38 | 1.9e-8 | NNH, 5.8e-8 |
| 100,000 | 664.85 | 0.00586 | 17,300 | 1508.46 | 4.0e-7 | C, 6.9e-7 |
| 120,000 | 772.65 | 0.00488 | 20,340 | 1514.42 | 2.0e-5 | C, 3.1e-5 |
| 140,000 | 854.53 | 0.00342 | 23,400 | 1521.52 | 1.3e-3 | C, 1.8e-3 |
| 160,000 | 911.14 | 0.00232 | 26,760 | 1528.74 | 0.059 | C, 0.080 |
| 170,000 | 932.33 | 0.00195 | 28,950 | 1532.05 | 0.40 | C, 0.82 |
| 178,280 | 945.91 | 0.00095 | 30,600 | 1529.78 | 10 | C, 6.75e6 |

29 variables:

| Step | t (units) | Step length | CPU s | T (K), lower end | Width of T (K) | Largest relative width |
|---|---|---|---|---|---|---|
| 1,000 | 26.40 | 0.0244 | 101 | 1499.98 | 9.0e-11 | CH2(S), 7.7e-6 |
| 20,000 | 392.96 | 0.0176 | 2,147 | 1501.44 | 1.6e-8 | C, 5.6e-8 |
| 40,000 | 713.62 | 0.0151 | 4,371 | 1510.82 | 1.5e-6 | C, 5.7e-7 |
| 60,000 | 980.09 | 0.0117 | 6,501 | 1542.73 | 1.6e-5 | C, 1.8e-6 |
| 70,000 | 1083.27 | 0.0088 | 7,459 | 1596.11 | 8.1e-5 | C, 5.0e-6 |
| 76,000 | 1130.94 | 0.0066 | 8,024 | 1697.41 | 1.3e-3 | C, 2.2e-4 |
| 77,000 | 1137.12 | 0.0056 | 8,127 | 1729.88 | 0.030 | C, 6.6e-3 |
| 78,000 | 1141.71 | 0.0035 | 8,231 | 1762.35 | 1.2 | C, 0.45 |
| 78,302 | 1142.56 | 0.0016 | 8,263 | 1765.33 | 10 | C, 167 |

**What this says.** With these settings, fixed in advance, CAPD did not reach the crossing for either equation. It says nothing about other settings, other versions, or CAPD in general, and we are not experts in CAPD. There is no interval for the crossing to put next to ours, so the runs neither confirm nor contradict our methane certificates. They also do not show that methane needs our method.

The logs are not in the repo yet. They are complete and have these SHA-256:

| Log | Lines, bytes | SHA-256 |
|---|---|---|
| `gri30.log` | 2,325, 359,417 | 4182c8db7cbe2387db34ab05b74110fad06d7f0982845156c84f175f69bca710 |
| `gri30-c2.log` | 1,026, 132,161 | 75bb8f309460a1aa4690fb0672207cfbc3eafb1654cf9f73630189d3a31addae |

### What the model got wrong

Added on 2027-01-01. The model gave 2.7e-5 K for 48 variables and 2.8e-6 K for 29 at the crossing. We ran it again, with the step lengths and orders of the counted runs:

    uv run python experiments/vign1/capd_frame.py gri30 --start 0 --finer 10 --h 0.0078 --order 10 --lines 25
    uv run python experiments/vign1/capd_frame.py gri30-c2 --start 0 --finer 10 --h 0.0244 --order 12 --lines 25

It gives 2.1e-5 and 3.2e-6 K, so the old numbers did not depend much on these options. The last column is the same model with `--without-frame`. The model bounds the widths after a step in two ways and takes the smaller one: from the frame, and as \|P\| w, from the widths w before the step and the matrix P of the step. `--without-frame` uses \|P\| w alone. CAPD's width is from the logged step nearest to that t, at most 1.2 units away.

| Variables | t | Width of T, CAPD (K) | Model | CAPD / model | Model without frame | CAPD / that |
|---|---|---|---|---|---|---|
| 48 | 92 | 1.8e-11 | 7.3e-13 | 25 | 7.3e-13 | 25 |
| | 276 | 2.2e-10 | 3.4e-11 | 6.6 | 3.4e-11 | 6.6 |
| | 366 | 8.2e-10 | 1.7e-10 | 4.9 | 1.7e-10 | 4.9 |
| | 455 | 3.4e-9 | 6.5e-10 | 5.2 | 7.8e-10 | 4.3 |
| | 541 | 1.8e-8 | 1.9e-9 | 9.1 | 4.2e-9 | 4.2 |
| | 626 | 1.3e-7 | 4.7e-9 | 28 | 3.1e-8 | 4.3 |
| | 708 | 1.6e-6 | 9.6e-9 | 170 | 3.7e-7 | 4.4 |
| | 786 | 3.7e-5 | 1.9e-8 | 2,000 | 8.1e-6 | 4.5 |
| | 859 | 1.7e-3 | 3.5e-8 | 48,000 | 3.5e-4 | 4.8 |
| | 926 | 0.20 | 6.8e-8 | 3.0e6 | 0.032 | 6.4 |
| 29 | 92 | 3.8e-10 | 2.3e-13 | 1,700 | 2.3e-13 | 1,700 |
| | 366 | 1.1e-8 | 4.8e-11 | 220 | 4.9e-11 | 220 |
| | 626 | 6.4e-7 | 1.0e-9 | 650 | 6.6e-9 | 97 |
| | 786 | 2.7e-6 | 3.4e-9 | 770 | 1.2e-6 | 2.3 |
| | 925 | 8.7e-6 | 1.2e-8 | 720 | 2.5e-3 | 0.003 |
| | 1028 | 3.0e-5 | 4.4e-8 | 680 | 62 | |
| | 1119 | 2.8e-4 | 3.8e-7 | 750 | 8.5e9 | |
| | 1128 | 6.2e-4 | 5.5e-7 | 1,100 | | |
| | 1134 | 6e-3 | 7.5e-7 | 8,000 | | |
| | 1139 | 0.13 | 1.0e-6 | 130,000 | | |

*48 variables.* The two part between t = 455 and t = 541, at about 40 to 47 % of the delay. After that CAPD's width grows as in the model without the frame: from t = 366 to t = 859 it grows by a factor of 2 million, and the ratio stays between 4.2 and 4.9. The log fits this. Every 1000 steps it gives the widths of T in the two parts of the frame form, C r0 and B r. Their sum was at least 850 times as wide as the enclosure in use in all 178 such lines: 1.8e-4 K against 1.1e-12 K at step 1,000, and 1e305 K near the end. So the narrow enclosure of T did not come from the frame, and up to t = 859 the growth is what one gets when the frame does not help. That was the model's error: in it the frame holds the width down from about t = 455 on. **Not explained:** why CAPD's frame was so wide from the start, the factor of 4 to 5 itself, and the faster growth after t = 859.

*29 variables.* The model is too low from the start, by 200 to 1,700 times. Between t = 626 and t = 1119 the ratio stays between 630 and 780, so the growth is about right there, and the model without the frame grows much faster than CAPD. In the log the two parts of the frame form come down to 1.17 times the enclosure in use. So here the frame did help, as far as we can tell. They part between t = 1119 and t = 1134, in the last 3 % of the delay. At the same place the frame form blows up in the log: for T from 4.4e-4 K at t = 1116 to 0.034 K at t = 1131 and 6.9e10 K at t = 1137. **Not explained:** why it does, and why the ratio is so large from the start.

The comparison rests on a model in floating point and proves nothing about CAPD. We did not look for settings that would avoid the growth.

## Sources

**Closest to ours**

| Source | What is bounded | Largest system; stiffness; temperature | Event time or state | Cost | Parts it has | Read |
|---|---|---|---|---|---|---|
| Morozov et al. 2025 [1] | Range of solutions over interval rate constants, by adaptive interpolation; no proved error bound seen. Monte Carlo runs lie inside | H2/O2: 6 species, 8 reactions; stiff Rosenbrock solver; temperature from constant internal energy. Also nozzle flow with 12 components and 15 reactions | Ignition delay as a range; how it is defined was not seen | Not noted | Energy equation, interval ignition delay | Full text |
| Eijgenraam 1981 [2] | Solution sets, by Taylor steps with transformed boxes | Small examples; stiffness not discussed as far as we searched; no kinetics seen | State | Not noted | Describes the methods of Hunger and Marcowitz | Introduction, text search |
| Neumaier 1993 [3] | Norm of S(t)⁻¹(x − p) for an approximate solution p, by logarithmic norms | Theory with one linear example of 2 variables; aimed at stiff problems; no kinetics | State | "Numerical results will be given in a subsequent paper" (p. 1) | Approximate solution, differential inequality, S(t) | Full text |
| Fazal and Neumaier 2013 [4] | Ellipsoid ‖U(t)(y − u(t))‖ ≤ Δ(t) around an approximate solution u | 1 to 3 variables, one of them a reaction-type example; no temperature | State | Not noted. "our results are not fully rigorous since we use a heuristic global optimization solver" (p. 10) | Approximate solution, moving coordinates | Main parts |
| Scott and Barton 2010 [5] | Each species over a range of parameters, by differential inequalities | Case-study sizes not seen; temperature is named as a parameter | State | Not seen | Componentwise inequalities, invariants | Abstract, introduction, excerpts |
| Tulsyan and Barton 2017 [7] | The same for stirred reactors, in sparser coordinates | Small illustrative networks; temperature a parameter | State | None found | Invariants, a constant linear transformation | Part 1 by text search; parts 2 and 3 abstracts |
| Qian and Platzer 2026 [11] | Reachable sets, as a safety property | 7 variables; Robertson; polynomial only | State | Robertson, 3 variables: traces of 61 to 767 MiB, checked in 103 to 1833 s. 8 of 17 benchmarks certified | Separate checker, exact rational input | Main text |

**Validated integrators and stiffness**

| Source | What is bounded | Largest system; stiffness; temperature | Event time or state | Read |
|---|---|---|---|---|
| Nedialkov, thesis 1999 [8] | State, by Taylor and Hermite–Obreschkoff methods with QR | Discusses the step limit for stiff problems; no kinetics seen | State | Parts |
| VNODE-LP 2006 [9] | State, by the same methods | Van der Pol with μ up to 1e4; no kinetics seen | State | Sections 1.1, 1.2, 1.4, 3.11, part of 2.1 |
| Nedialkov and Jackson 2002 [10] | Survey of these methods | The error term limits the step on stiff problems even for the implicit formula | State | Full text |
| Immler 2018 [12] | State, by a formally verified Runge–Kutta solver | Oil reservoir problem, "stiff around time t = 35", small steps needed there; CAPD and VNODE "clearly outperform the other tools" on it | State and return maps | Chapter 7, text search |
| CAPD 2020 [13] | State, derivatives, Poincaré maps | Up to 80 variables; stiffness not mentioned | **Both** | Sections 1, 2.1, part of 2.2 |
| DynIbex 2016 [14] | State of DAEs, by validated implicit Runge–Kutta methods | Small examples; Radau IIA chosen because DAEs are stiff; no kinetics seen | State | Text search |
| Walawska and Wilczak 2015 [15] | State and derivatives, by an implicit method | 10 variables, "moderately stiff" (Kuramoto–Sivashinsky) | State | Numerical tests |
| Tran et al. 2015 [16] | Nothing: a test set, checked only for whether the tools start | 28 variables; HIRES 8, Pollution 20, Robertson 3; no temperature equation | – | Full text |
| ARCH-COMP 2022–2026 [17] | Reachable sets | Robertson, 3 variables, stiff, no temperature | State | Robertson sections |
| Flow\* 2013 [18] | Taylor-model flowpipes, hybrid systems | Continuous: 9 variables. 7-variable reaction: 469 s to t = 1e-3 with steps of 2e-6. No "stiff" in the text, no temperature | State | Section 3, Table 1 |
| Makino and Berz (COSY INFINITY) [19] | Taylor models with preconditioning, QR among them | Small examples; stiffness not mentioned | State | Report by text search; 2006 paper abstract, introduction |
| Neher, Jackson, Nedialkov 2007 [20] | Taylor models against interval methods | Overestimation may "enforce miniscule step sizes, or even bring about premature abortion" | State | Abstract, introduction |
| van der Hoeven [21] | High-precision balls for a constant diagonal linear part plus a polynomial | "It has long been an open problem to develop efficient reliable integrators for stiff differential equations" (p. 2); the paper's own first algorithms "typically lead to heavily overestimated error bounds" (p. 17) | State | Introduction, start of section 6 |
| ValEncIA-IVP 2013 [32] | State, as an approximate solution plus error bounds, or by exponential enclosures | Exponential enclosures work best for "asymptotically stable, linear dynamics" that are decoupled (section 3.3); no kinetics seen | State | Text search |
| Rihm 1994 [22] | Survey | "modifications for stiff systems are not useful unless the stepsize exceeds the stepsizes in explicit methods" (section 9) | State | First page, section 9 |
| Lin and Stadtherr 2006 [23] | ODEs with interval parameters, by Taylor models | 2-variable bioreactor, Lorenz, double pendulum; no temperature | State | Examples |

**Near the application, but another question**

| Source | What it does | Read |
|---|---|---|
| Singer and Barton 2006 [6] | Bounds for parameter-dependent ODEs, by differential inequalities | Abstract |
| Scott and Barton 2013 [24] | Differential inequalities with a polyhedral a priori enclosure. Calls the 2010 approach "less widely applicable and less effective in practice" | Abstract, excerpt |
| Singer, Taylor, Barton, Green 2006 [25] | Guaranteed best fit of rate parameters to data. No ignition | Abstract |
| Vaitiev and Mustafina 2014 [26] | Two-sided solutions for interval rate constants, integrated with "an approximate explicit fourth-order Runge–Kutta method" (our translation), so not a proof. No combustion seen | Parts |
| Morozov et al. 2018 [27] | The algorithm of [1] on kinetics "including combustion processes" (our translation) | Abstract |
| Hamilton–Jacobi reachability of thermal runaway, 2022 [28] | Batch reactor with temperature and one reaction, on a numerical grid. Chosen simple because of the "curse of dimensionality" | Preview |
| Range validation of reduced kinetics models, 2007 [29] | Reduced models with a proved range of conditions where they stay valid. About the error of the model, not an enclosure of a solution | Abstract |
| Matsue and Takayasu 2019 [30] | Proved blow-up times with exponential nonlinearity, motivated by thermal runaway. A discretised heat equation, no mechanism | Part |
| Feyzishendi et al. 2025 [31] | Machine-checked bounds for isothermal reactors with small networks | Abstract, introduction |

Adjoint methods estimate the error of a computed quantity but do not bound it. We saw only titles and abstracts.

## Not read

| Source | What we would need |
|---|---|
| Hunger 1971; Marcowitz 1973 (thesis, Cologne) and 1975; Lohner's thesis and papers. Known here only through [2], [4], [8], [9] and [10]. **Marcowitz matters most**: he applied his method to spacecraft re-entry | A library |
| Scott and Barton 2010, full text. It matters for the case-study sizes | Journal access (Elsevier) |
| Singer and Barton 2006, full text | Journal access (SIAM) |
| Scott, MIT thesis 2012 (hdl 1721.1/76539) and Singer, MIT thesis 2004 (hdl 1721.1/28662) | A browser: the PDFs are at DSpace, but our tool got an HTTP error |
| Tulsyan and Barton 2017, parts 2 and 3; Scott and Barton 2013 | Journal access (Elsevier) |
| Singer et al. 2006, full text | Journal access (ACS) |
| Morozov et al. 2018, and Gidaspov et al. 2021 (doi:10.1134/S0965542521090098). They may define the ignition delay and discuss the error | Journal access |
| Kühn 1998, zonotopes around an approximate orbit (doi:10.1007/BF02684450) | Journal access |
| Kirlinger and Corliss, and Gong, on implicit and stiff interval methods, both cited in [22] | A library |
| The continuous QR literature, for whether anybody added rigorous bounds | Time; titles only so far |

## Searches

Run on 2026-12-30. We looked only at the top results the tool returned for each.

With a search API:

    validated integration ignition delay combustion interval arithmetic rigorous bounds
    rigorous enclosure ignition delay time chemical kinetics mechanism verified ODE solver
    guaranteed bounds thermal explosion ODE interval arithmetic computer-assisted proof
    validated ODE solver stiff chemical kinetics interval Taylor model
    reachability analysis combustion chemical kinetics hydrogen mechanism verified
    verified reachable set stiff chemical kinetics temperature Arrhenius nonlinear Taylor model
    interval arithmetic Cantera CHEMKIN rigorous error bounds kinetics
    dissertation validated solution stiff ordinary differential equations combustion interval
    Scott Barton tight efficient bounds on the solutions of chemical kinetics models pdf
    Scott Barton bounds on the solution sets reaction invariants improved relaxations affine invariants chemical kinetics
    Neumaier Global rigorous and realistic bounds for the solution of dissipative differential equations
    VNODE-LP a validated solver for initial value problems in ordinary differential equations Nedialkov technical report
    Makino Berz suppression of the wrapping effect by Taylor model-based verified integrators shrink wrapping preconditioning
    Flow*: an analyzer for non-linear hybrid systems Chen Abraham Sankaranarayanan
    Xin Chen reachability analysis of non-linear hybrid systems using Taylor models dissertation
    CAPD::DynSys: a flexible C++ toolbox for rigorous numerical analysis of dynamical systems
    Zgliczynski C1 Lohner algorithm
    ARCH-COMP22 category report nonlinear dynamics Robertson chemical reaction
    ARCH-COMP23 category report nonlinear dynamics Robertson
    ARCH-COMP24 category report continuous hybrid systems nonlinear dynamics Robertson
    ARCH-COMP25 category report nonlinear dynamics Robertson
    validated implicit methods stiff ODE interval Hermite-Obreschkoff stiff problems
    validated enclosure stiff initial value problems logarithmic norm approximate solution differential inequality
    Lohner enclosing the solutions of ordinary initial value problems moving frame QR parallelepiped
    rigorous integration dissipative systems slow manifold validated numerics fast-slow
    interval methods for stiff problems singularly perturbed validated integration
    validated implicit Runge-Kutta guaranteed integration DynIbex stiff
    guaranteed error bounds stiff differential equations a posteriori logarithmic norm rigorous computable
    Fazal Neumaier error bounds for initial value problems by optimization
    validated integration of combustion chemical kinetics with energy equation temperature Arrhenius interval enclosure
    reachability analysis thermal runaway batch reactor Arrhenius temperature verified interval
    rigorous enclosure thermal explosion ODE computer-assisted proof
    computer-assisted proof ignition combustion chemical kinetics
    guaranteed bounds ignition delay time uncertainty interval analysis hydrogen mechanism
    Cantera interval arithmetic verified integration
    CHEMKIN interval arithmetic validated ODE solver
    dissertation verified integration stiff chemical kinetics interval methods
    validated Poincare map event time rigorous first crossing time ODE enclosure
    verified implicit Runge-Kutta stiff ODE enclosure Radau interval
    VALENCIA-IVP exponential state enclosure stiff systems Rauh
    componentwise error bound approximate solution differential inequality QR moving orthogonal frame continuous rigorous ODE
    continuous orthonormalization rigorous error bounds ODE upper triangular Jacobian enclosure
    a posteriori rigorous error bound stiff ODE logarithmic norm approximate solution verified
    certificate checking ODE solution enclosure independent checker validated numerics
    rigorous integration dissipative systems stiff ODE isolating block enclosure Zgliczynski Wilczak
    Scott Barton bounds chemical kinetics reaction invariants reachable sets extension 2020
    adjoint error estimation ignition delay time a posteriori
    Morozov Reviznikov Gidaspov adaptive interpolation algorithm chemical kinetics interval parameters combustion hydrogen oxygen
    интервальные параметры химическая кинетика горение водород кислород адаптивная интерполяция задержка воспламенения
    гарантированные оценки решения жестких систем ОДУ химическая кинетика интервальный метод
    Verifizierte Lösung steifer Differentialgleichungen Einschließung Reaktionskinetik
    Kühn rigorously computed orbits of dynamical systems without the wrapping effect zonotope
    Eijgenraam solution of initial value problems using interval arithmetic stiff
    Fazal Neumaier Error bounds for initial value problems by optimization Soft Computing 2013
    papers citing Neumaier Global rigorous and realistic bounds for the solution of dissipative differential equations
    rigorous numerics fast-slow systems slow manifold validated large time steps stiff ODE Lohner
    validated reachability large-scale stiff reaction network 50 species interval enclosure
    Vaitiev Mustafina uncertainty regions of kinetic parameters mathematical models chemical kinetics interval arithmetic

With a general web search:

    Scott MIT thesis "reachability analysis" "deterministic global optimization of differential-algebraic systems" chemical kinetics bounds full text dspace
    validated numerics rigorous enclosure ignition delay detailed combustion mechanism GRI-Mech interval ODE solver
    Singer MIT thesis 2004 "global dynamic optimization" combustion kinetics parameter estimation bounds state "dspace"
    "ignition delay" OR "thermal explosion" "interval arithmetic" OR "validated integration" OR "verified enclosure" OR "computer-assisted proof" chemical kinetics ODE

Citations were followed only through these searches and the cited-by lists that publisher pages show (Singer and Barton 2006). We had no citation database.

## References

1. A. Yu. Morozov, D. L. Reviznikov, V. Yu. Gidaspov, "Interval models of nonequilibrium physicochemical processes", Discrete and Continuous Models and Applied Computational Science 33(2) (2025) 184–198, doi:10.22363/2658-4670-2025-33-2-184-198
2. P. Eijgenraam, "The solution of initial value problems using interval arithmetic", Mathematical Centre Tracts 144, Amsterdam (1981), ir.cwi.nl/pub/13004
3. A. Neumaier, "Global, rigorous and realistic bounds for the solution of dissipative differential equations. Part I: Theory" (1993), arnold-neumaier.at/ms/ode.pdf; published version doi:10.1007/BF02276880
4. Q. Fazal, A. Neumaier, "Error bounds for initial value problems by optimization", Soft Computing (2013), doi:10.1007/s00500-013-1007-9; pages from arnold-neumaier.at/ms/ivpBounds.pdf
5. J. K. Scott, P. I. Barton, Comput. Chem. Eng. 34 (2010) 717–731, doi:10.1016/j.compchemeng.2009.11.021
6. A. B. Singer, P. I. Barton, SIAM J. Sci. Comput. 27 (2006) 2167–2182, doi:10.1137/040604388
7. A. Tulsyan, P. I. Barton, "Interval enclosures for reachable sets of chemical kinetic flow systems", Chem. Eng. Sci. 166 (2017), part 1: 334–344, doi:10.1016/j.ces.2017.01.045; part 2: doi:10.1016/j.ces.2016.12.021; part 3: doi:10.1016/j.ces.2017.02.047
8. N. S. Nedialkov, PhD thesis on validated solutions of initial value problems, University of Toronto (1999)
9. N. S. Nedialkov, "VNODE-LP: a validated solver for initial value problems in ordinary differential equations", technical report, McMaster University (2006)
10. N. S. Nedialkov, K. R. Jackson, "Some recent advances in validated methods for IVPs for ODEs", Appl. Numer. Math. (2002), doi:10.1016/S0168-9274(01)00155-6
11. Qian, Platzer, "Proof Checking Continuous Reachability", arXiv:2611.25303
12. F. Immler, "A Verified ODE Solver and Smale's 14th Problem", PhD thesis, TU München (2018)
13. T. Kapela, M. Mrozek, D. Wilczak, P. Zgliczyński, "CAPD::DynSys: a flexible C++ toolbox for rigorous numerical analysis of dynamical systems", arXiv:2010.07097; code: github.com/CAPDGroup/CAPD
14. "Validated Simulation of Differential Algebraic Equations with Runge-Kutta Methods" (DynIbex), Reliable Computing 22 (2016) 56–77
15. I. Walawska, D. Wilczak, arXiv:1509.07388
16. H.-D. Tran, L. V. Nguyen, T. T. Johnson, benchmark paper on nonlinear reachability from a test set for initial value problem solvers, EPiC Series 34 (2015) 89–97
17. ARCH-COMP category reports: continuous and hybrid systems with nonlinear dynamics, 2022 to 2026, section 3.2. The 2021 report (L. Geretti et al., section 3.1) gives 22 to 5094 s and widths of 1.2e-9 to 1.4e-3
18. X. Chen, E. Ábrahám, S. Sankaranarayanan, "Flow\*: an analyzer for non-linear hybrid systems", CAV 2013
19. K. Makino, M. Berz, "Suppression of the wrapping effect by Taylor model-based verified integrators: long-term stabilization by preconditioning", Int. J. Differ. Equ. Appl. (2006), and an MSU report on the same subject
20. M. Neher, K. R. Jackson, N. S. Nedialkov, "On Taylor model based integration of ODEs", SIAM J. Numer. Anal. 45 (2007) 236–262, doi:10.1137/050638448; read as a 2006 manuscript
21. J. van der Hoeven, "On high precision integration of stiff differential equations", texmacs.org/joris/stiff/stiff.pdf
22. R. Rihm, "Interval methods for initial value problems in ODEs", in J. Herzberger (ed.), Topics in Validated Computations (1994)
23. Y. Lin, M. A. Stadtherr, "Validated solution of initial value problems for parametric ODEs", Appl. Numer. Math. (manuscript), and REC 2006
24. J. K. Scott, P. I. Barton, Automatica 49 (2013) 93–100, doi:10.1016/j.automatica.2012.09.020
25. A. B. Singer, J. W. Taylor, P. I. Barton, W. H. Green, J. Phys. Chem. A (2006), doi:10.1021/jp0548873
26. V. A. Vaitiev, S. A. Mustafina, Bulletin of the South Ural State University, Mathematical Modelling, Programming & Computer Software 7 (2014) 99–110, doi:10.14529/mmp140209 (in Russian)
27. A. Yu. Morozov, D. L. Reviznikov, V. Yu. Gidaspov, Matem. Modelirovanie 30(12) (2018) 129–144; English: Math. Models Comput. Simul. 11 (2019) 622–633, doi:10.1134/S2070048219040100
28. "Thermal runaway avoidance using Hamilton–Jacobi reachability and model predictive control", Comput. Chem. Eng. (2022), article S0098135421003835
29. O. O. Oluwole, P. I. Barton, W. H. Green, Combust. Theory Model. 11 (2007) 127–146, doi:10.1080/13647830600924601
30. K. Matsue, A. Takayasu, arXiv:1902.01842
31. Feyzishendi et al., "Formal verification of isothermal chemical reactors", arXiv:2509.01130
32. A. Rauh et al., on exponential state enclosures in ValEncIA-IVP, Reliable Computing 19 (2013) 66–90
33. L. Dieci, E. S. Van Vleck, "Computation of orthonormal factors for fundamental solution matrices", Numer. Math. 83 (1999) 599–620, doi:10.1007/s002119900083 (abstract only)
34. G. Dahlquist, "Stability and error bounds in the numerical integration of ordinary differential equations", Trans. Royal Inst. of Technology, Stockholm (1959), on logarithmic norms. Not read; seen as cited in search results, as is G. Söderlind, BIT 46 (2006), doi:10.1007/s10543-006-0069-9, on their history
