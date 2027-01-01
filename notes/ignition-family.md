# One ignition interval for a family of mechanisms

[validated-ignition.md](validated-ignition.md) proves an interval for one mechanism, read digit by digit. For methane its relative width is 2.8e-22, and a change of all rates by 1e-20 moves the delay by many
such widths. So that statement hangs on the last digit of every convention. Here we want one interval [a, b] that holds for every mechanism whose rates lie within a factor of 1 ± δ of the printed ones.

Labels: **[proven]** by the argument written here, **[enclosed]** by a checker in ball arithmetic, **[floats]** measured in floating point and not a proof, **[guess]**.

This note uses the words of section 2 of [validated-ignition.md](validated-ignition.md) and the formulas of part 1 of [ignition-model.md](ignition-model.md). There d is the defect of the polynomials. The size of the family is therefore called δ here, not d.

## 1. The statement

Number the *directions* r of the mechanism: each reaction line has a forward one and, unless it is irreversible, a backward one. A line marked DUPLICATE is a reaction of its own. Let Q_r(x) be the rate of direction r alone, in mol/(cm3 s),
so that q = Q_forward − Q_backward for a line, and let ν_kr be the net change of species k in direction r (for a backward direction the negative of that of the line). For constants θ = (θ_r) let f_θ be the vector field of
[ignition-model.md](ignition-model.md), section 1.6, with

    omega_k = SUM_r θ_r ν_kr Q_r        in place of        omega_k = SUM_r ν_kr Q_r.

In a direction without REV line, Q_backward is computed from the printed k_f, as k_f/Kc, and gets its own factor. So θ_forward ≠ θ_backward is allowed, and such a member has another equilibrium constant than the thermo data give.

> **Claim.** Let 0 ≤ δ < 1. For every choice of constants θ_r in [1 − δ, 1 + δ], one per direction, the solution of x' = f_θ(x) with the initial state of the certificate exists up to b, has T < T0 + rise on [0, a] and T > T0 + rise at b.
> So its first time at T0 + rise lies in [a, b], with the same a and b for all θ.

It follows from conditions on a certificate (section 4) that contain δ. With δ = 0 they are the old ones.

## 2. Elements and energy stay exact **[proven]**

The reduced system takes the base species from the element sums and from U0. That has to stay right for every θ.

*The full system.* All species and T, with dc_k/dt = SUM_r θ_r ν_kr Q_r =: omega_k and dT/dt = − SUM_k u_k omega_k / SUM_k cv_k c_k (u and cv over R).

- *Elements.* The code checks SUM_k n_ek ν_kr = 0 for each line and each element e in rational numbers. A direction has ν of its line or its negative, so the same holds for each direction. Then SUM_k n_ek omega_k = SUM_r θ_r Q_r SUM_k n_ek ν_kr = 0
  for any numbers θ_r.
- *Energy.* d/dt SUM_k u_k(T) c_k = SUM_k u_k omega_k + (SUM_k cv_k c_k) dT/dt = 0 by the equation for T. This holds for any omega.
- *Initial values.* c(0), T0 and so U0 and the element sums do not depend on θ.

So a solution of the full system satisfies the same linear equations as for θ = 1, with the same numbers: amount_b, share_bj, N_b and U0 do not contain a rate. The base concentrations are the same functions of x, and the free part solves x' = f_θ(x).

*Conversely*, let x solve x' = f_θ(x) and define the base concentrations by these equations. Differentiate them: SUM_k n_ek dc_k/dt = 0 and SUM_k u_k dc_k/dt + (SUM_k cv_k c_k) dT/dt = 0. By the two points above the omega_k satisfy the same equations, and
dc_k/dt = omega_k for the free species. So the differences dc_b/dt − omega_b solve the homogeneous linear system of the base, which has only the solution 0 if the element matrix of b_1, …, b_(m−1) is regular and SUM_b N_b u_b(T) ≠ 0.
Both are conditions on T and the thermo data, not on θ. They are checked already: the second on the whole tube. Every member is thus the reduced system in the same variables. ∎

## 3. How far a member is from the printed mechanism **[proven]**

The base concentrations at a point x do not depend on θ, so neither does Q_r(x). Hence, at every x at which f is defined,

    f_θ(x) − f(x) = SUM_r (θ_r − 1) F_r(x) Q_r(x),

    (F_r)_k = ν_kr   for a free species k,        (F_r)_T = − SUM_k u_k(T) ν_kr / SUM_k cv_k(T) c_k.

In F_T the upper sum runs over all active species, base included. Let K be a set of points x, and let G_i be a number with

    G_i ≥ SUM_r |(F_r)_i(x)| |Q_r(x)|        for all x in K.                                  (1)

Then **|f_θ(x) − f(x)|_i ≤ δ G_i for all x in K and all θ in the family.** The sum has one term per direction. So these are gross rates: near partial equilibrium the forward and backward terms of a line nearly cancel in f, and they add in G. That is needed, since
θ_forward = 1 + δ, θ_backward = 1 − δ is a member. For one x and one i the change δ SUM_r |(F_r)_i(x)| |Q_r(x)| is reached, by θ_r − 1 = ± δ with the signs of the terms. That is δ times the sum at this point, not δ G_i: G_i is any upper bound and may be larger. One choice of θ does not in general reach it for all i and all times.

Nothing here uses the sign of a concentration. The tube around a radical that starts at 0 contains negative values, where Q_r may be negative; therefore |Q_r|.

## 4. The two certificates with δ **[proven]**

**f_θ is as smooth as f.** The checkers show that every Q_r is defined and bounded on the tube: T > 0; for Troe reactions [M] > 0 and Fcent > 0, since logarithms are taken; for every falloff reaction k_inf + k_0 [M] not zero; and no other denominator zero
([ignition-model.md](ignition-model.md#23-ten-points), section 2.3, point 10). There each Q_r, 1/SUM cv_k c_k and the base concentrations are analytic in x, so f_θ is too.
x' = f_θ(x) is autonomous, with a unique solution as long as x is in the tube.

**Component-wise certificate** (`check.py`). Conditions 1 and 2 stay as they are, with (1) on the box |x − p| ≤ w as an addition to 2. Condition 3 becomes

    3_δ.   w_i' > J_ii w_i + SUM_(j≠i) |J_ij| w_j + |d_i| + δ G_i.

J is the Jacobian of the printed f, not of f_θ, and d = p' − f(p) also belongs to the printed f.

> **Then |x_i − p_i| ≤ w_i for the solution x of every member, up to the end of the last piece, and it exists that long.**

*Proof.* Fix θ, let x solve x' = f_θ(x), x(0) as given, and e = x − p. While x is in the box,

    e' = f_θ(x) − p' = [f(x) − f(p)] − d + [f_θ(x) − f(x)] = A e − d + h,        |h_i| ≤ δ G_i,

where A is the mean of J over the segment from p to x. The segment is in the box, so the entries of A lie in the enclosures of J. The last bracket is taken at x, which is in the box, so section 3 applies. At a time with |e_i| = w_i for some i and |e_j| ≤ w_j for all j, w_i > 0 gives

    |e_i|' ≤ J_ii |e_i| + SUM_(j≠i) |J_ij| |e_j| + |d_i| + |h_i| < w_i'.

From here the proof of section 2 of [validated-ignition.md](validated-ignition.md) goes through word for word: just after a start with |e_i| = w_i the difference |e_i| − w_i is negative, it cannot return to 0 from below, joints are covered by 1, and on the compact boxes f_θ is smooth, so the solution continues.
At t = 0 all members start in x(0), so 1 is unchanged. The conditions contain δ and G but not θ; therefore one certificate serves all members. ∎

*Checked at the ends.* On a subinterval G is one number, so the right side of 3_δ is still linear in t.

**Certificate in a moving frame** (`check_frame.py`). Everything stays, except that (1) is required on the tube |x_i − p_i| ≤ ρ_i of each part and that

    g ≥ |P⁻¹| S⁻¹ (|d| + δ G)        in place of        g ≥ |P⁻¹| S⁻¹ |d|.

*Proof.* With e = S P z and e' = A e − d + h as above,

    z' = P⁻¹ (S⁻¹ A S P − P') z − P⁻¹ S⁻¹ (d − h),        |P⁻¹ S⁻¹ (d − h)| ≤ |P⁻¹| S⁻¹ (|d| + δ G) ≤ g.

M bounds the same matrix as before, since A is again a mean of the Jacobian of the printed f. The comparison for z holds as before as long as x is in the tube. x is strictly inside at the start of each part, and a first time with |x_i − p_i| = ρ_i contradicts condition 6. ∎

*A smaller g.* h = SUM_r (θ_r − 1) F_r Q_r, so |P⁻¹ S⁻¹ h| ≤ δ SUM_r |P⁻¹ S⁻¹ F_r Q_r|, and g ≥ |P⁻¹| S⁻¹ |d| + δ SUM_r |P⁻¹ S⁻¹ F_r Q_r| is enough. Here each column is turned into the frame before the absolute value is taken. It is never larger than the g above, and section 9 shows what it gains.

**The event.** For every member T < T0 + rise on [0, a] and T > T0 + rise at b. The first is checked as T ≤ p_T + w_T < T0 + rise on every part that begins before a, up to a; if a is a joint, the bound at a is that of the part on its left.
For a = 0 no part begins before a. Then only T(0) = T0 < T0 + rise is needed, that is rise > 0, and p_T + w_T at 0 may be above the target (as in [validated-ignition.md](validated-ignition.md#2-the-argument), section 2). The second is checked as T ≥ p_T − w_T > T0 + rise at b.
In the frame the bound S_T SUM_j |P_Tj| w_j takes the place of w_T. T is continuous, so the first time at T0 + rise is in (a, b). To first order

    b − a ≈ 2 w_T / T'        at the crossing,

and w_T contains the part made by δ G, which is proportional to δ while δ is small. a and b are exact numbers in the certificate; the estimate is no part of the proof.

**Remark, not proven and not claimed: factors that are not constant.** Of θ the proof uses only |θ_r − 1| ≤ δ at the current point, the conservation laws, which hold for any numbers θ_r, and existence and uniqueness of the solution. So we expect the same bound for factors that are smooth
functions of x, or continuous functions of t. We have not written that proof out, and the claim is for constants. Section 5 shows why this matters.

## 5. What δ covers

**Covered.** A constant factor within 1 ± δ on a rate: a changed pre-exponential factor A of a line, or of its REV line, with any combination over the lines. For a reaction without REV line, a factor on A of the forward direction acts on both directions
(k_b = k_f/Kc). It is the member θ_forward = θ_backward. For falloff a common factor on both k_inf and k_0 is such a factor, since Pr does not change.

**Not covered: changes whose factor depends on T or on the concentrations.** These are not constants, so they fall under the unproven remark at most:

- an activation energy or an exponent n: the factor is exp(−ΔE/(RT)), or T^Δn;
- a third-body efficiency, or only one of k_inf and k_0 of a falloff reaction: the factor depends on the mixture;
- the thermo data: they act on Kc, on the heat release and on cv. The last two are not rate factors at all.

**The gas constant.** R = 8.314462618 instead of 8.31446261815324 is a relative change of ε = −1.8e-11. In our formulas it acts in three places. The factors in the first two rows are written to first order in ε:

| Place | Effect | A rate factor? |
|---|---|---|
| E cal/(R T) in k | factor 1 + ε E/(RT) on k; E/(RT) is at most 54.4 for hydrogen (T ≥ 1100 K) and 42.5 for GRI-Mech 3.0 (T ≥ 1500 K), so the change is at most 1.1e-9 and 7.9e-10 | yes, but it depends on T |
| (P0/(R T))^dn in Kc | factor 1 − ε dn on Kc, about 2e-11 for each change of the mole number by 1 | yes, constant |
| c(0) = p/(R T0) | factor 1/(1 + ε), about 1 − ε, on all initial concentrations, inert ones too | no, but see below |

The equation for T is not in the table. It contains u_k/R and cv_k/R, which the NASA coefficients give directly, so R cancels there. (Our plan for this work listed the energy equation as a fourth place. For this reactor that is wrong.)

*The initial concentrations.* In the reduced variables this change is no addition to w(0): the free species start at 0 and T at T0, whatever R is. It changes amount_b, the inert amounts and U0, hence f itself. There is a cleaner way to see it. Put c = λ c̃ with λ = 1/(1 + ε), exactly. Then c̃ has the old initial
values, the equation for T does not change (its numerator and denominator both get λ), and dc̃_k/dt = SUM_r ν_kr Q_r(λ c̃)/λ. For a direction without falloff, Q_r is homogeneous in c of a degree m_r (the number of colliding molecules, M included), so this is the constant factor λ^(m_r − 1), at most
3.7e-11 away from 1 for 1 ≤ m_r ≤ 3 **[proven]**: ε = −1.84305…e-11 and λ² − 1 = 3.68610…e-11, in fractions (`tests/test_ignition_family.py`). T(t) is the same in both. For a falloff direction the factor depends on [M] and T, because k_f does. So a change of p or R in c(0) alone is covered for a mechanism without falloff, and not for ours, which have falloff reactions.

So a change of R is not covered by the claim, at any δ. If the remark of section 4 were proven, δ = 2e-9 would be more than the change of k in both files, but the change of c(0) in falloff directions would still need its own bound.

**Not covered, and larger than any δ in this note:** these stay stated conventions.

| Convention | Relative change |
|---|---|
| standard pressure 1 bar instead of 1 atm | 1.3e-2 on Kc for each change of the mole number by 1 |
| R = 1.987 cal/(mol K) in E/(RT), instead of 1.98720… | 1.0e-4 · E/(RT) on k, so some 1e-3 |
| 1 cal = 4.1868 J instead of 4.184 J | 6.7e-4 · E/(RT) on k, so some 1e-2 |

And, as in validated-ignition.md: the uncertainty of measured rate coefficients is a matter of percents to factors.

## 6. The guess before any run

**[guess]**, written down before the first number: hydrogen at 1100 K closes at δ = 1e-10 with a relative width of [a, b] of 1e-6 to 1e-5. Methane closes only near δ = 1e-14, because the growth of its bound rises steeply once the tube is wider than about 1e-8.

## 7. Hydrogen at 1100 K

**What the family really does [floats].** family_floats.py integrates the linear equation for the effect of each of the 42 directions on the delay. To first order the delays of the family fill τ (1 ± 1.27 δ), so no interval can have a relative width below 2.53 δ. One line decides most of it: the forward direction of line 20 has the share −0.85 of a relative change of the delay per relative change of its rate, line 22 forward −0.15 and line 40 forward +0.12.

**What the bound gives.** search_family.py computes the polynomials and the bounds w. Unlike in search.py, the box follows the bounds of each variable; a fixed box fails already at δ = 1e-9. Relative width is (b − a)/b. The fourth column is a diagnostic of the search, in floats, and no part of the proof: the largest w_i/s_i over the free concentrations and all subintervals. w_i is the larger of its values at the two ends of the subinterval. s_i is the larger of |p_i| at the begin and |p_i| at the end of the polynomial piece that contains the subinterval. It is not w_i/x_i, which is undefined at t = 0, where the free concentrations are 0. There is no floor under s_i.

| δ | relative width of [a, b] | width / δ | largest w_i/s_i | label |
|---|---|---|---|---|
| 0 | 1.5e-12 | | 3.8e-10 | search only |
| 1e-10 | 5.58e-9 | 56 | 5.1e-7 | **[enclosed]**, section 8 |
| 1e-8 | 5.59e-7 | 56 | 5.1e-5 | **[enclosed]**, section 8 |
| 1e-6 | 6.24e-5 | 62 | 6.6e-3 | **[enclosed]**, section 8 |
| 4e-6 | 3.92e-4 | 98 | 7.4e-2 | **[enclosed]**, section 8 |
| 6e-6 | 9.47e-4 | 158 | 0.36 | search only |
| 8e-6, 1e-5 | does not close | | | |

"Search only" means computed with enclosures by the search but not run through the checker. Settings: growth step 0.025, 2 K, order 8, polynomials up to 30 K after the target; 83 pieces and 1202 subintervals up to b.

- The largest δ is between 6e-6 and 8e-6 with these settings. Near it the bound of a concentration is a good part of the concentration itself.
- For small δ the width is 56 δ. The linear form of the same bound, without any step error, gives 30.8 δ, and the family itself 2.53 δ **[floats]**. So a factor of 12 is lost by taking absolute values and nearly another 2 by the steps.
- The steps matter much. At δ = 1e-8 the growth step 0.4 gives 1.1e-4, 0.1 gives 1.6e-6 and 0.025 gives 5.6e-7 (search only).

**Against the guess.** It closes at 1e-10, as guessed, and up to 6e-6, which we did not expect. The guessed width of 1e-6 to 1e-5 holds for coarse steps only (2.8e-6 in a checked certificate with growth step 0.4); with fine steps it is 5.6e-9.

## 8. Checked certificates for hydrogen **[enclosed]**

check_family.py is the checker of the component-wise certificate with condition 3_δ. It is a new file: its loop is a copy of the one in check.py with a few changed lines, and a test lists them all. When it was written, check.py and check_frame.py stayed as they were, so no old certificate needed a new check for it. Since then all three have changed: the [README of the records](../experiments/vign1/records/README.md) says what and when. family.py has the directions, their columns F_r and the gross rates G.

Hydrogen in air, 1100 K, 1 atm, rise 400 K. For every member of the family the first time at T0 + rise is in

| δ | [a, b] in s | relative width |
|---|---|---|
| 1e-10 | [7.8290331661296e-05, 7.8290332098478e-05] | 5.59e-9 |
| 1e-8 | [7.8290310002076e-05, 7.8290353757450e-05] | 5.59e-7 |
| 1e-6 | [7.8287897025387e-05, 7.8292784208576e-05] | 6.25e-5 |
| 4e-6 | [7.8275359131127e-05, 7.8306048990768e-05] | 3.93e-4 |

Each check takes about 30 s of CPU time, a search 6 s after 41 s for the polynomials, which serve all δ. The files (0.6 MB each) are not in the repository. Their SHA-256:

| δ | SHA-256 of the certificate |
|---|---|
| 1e-10 | `8ea8580a29343f1e4d98cb0a565e4c817ac89b66ee99bcec7990bbfc3cee4c50` |
| 1e-8 | `a6dd410716e5fa1558be60563d7304994f7a91fc77712b10a02a9961c7bc209a` |
| 1e-6 | `10f02c65c3267f397f0177ed03c570b0de22a6ec346a8eec3fbfe6536e0c1ca1` |
| 4e-6 | `dfc31405a2132181da938007bc53de71a3f8417338a7febae35cb50fb6222569` |

These commands make and check one again:

    uv run python experiments/vign1/search_family.py out/h2-family.json --delta 1e-6
    uv run python experiments/vign1/check_family.py out/h2-family.json cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt

All four contain the interval of the merged certificate for the printed mechanism, [7.8290331879886e-05, 7.8290331879888e-05] s, as they must.

**What the tests show** (tests/test_ignition_family.py). With delta 0 the checker gives the same results and the same refusals as check.py, for a small system and for hydrogen. A certificate is refused if G is half of what it should be, or if net rates are used in place of gross rates.
Members of the family (all factors up, all down, forward up and backward down, random), integrated in floats, stay inside the bounds w and reach the target inside [a, b]. For the small system the delays of members, certified one by one with check.py, are inside too and fill more than 0.3 of the interval.

**Two errors of the search, found by the checker and the tests.** The search is not trusted, and here that mattered. A first version ended its polynomials just after the target, too early for b at larger δ. Later its margin of 1e-9 on the matrix was too small: the enclosure on the final bounds may be larger, by some 1e-8, than the one on the wider box used in the search. Both certificates were refused; both errors are repaired, and the table of section 7 was made after that.

## 9. Methane **[floats]**, no certificate

family_frame.py takes the path, the subintervals and the frame of the methane certificates named in [validated-ignition.md](validated-ignition.md) and computes how far condition g of section 4 lets the bound go. No certificate was made or changed.
M and both g are sampled at 3 points of every subinterval. M with the tube is enclosed on every 64th subinterval only (every 96th for 10 atm), and what the tube adds is linear between them. So these are floats around some enclosed parts. They leave out the defect, and a checker, which has to bound g on the whole tube, will reach a little less.

**The shape of the tube decides.** The certificates of check_frame.py have a tube of one relative width r for all variables and times. For a family that is a bad shape. At 1 atm (M enclosed on every 32nd subinterval):

| relative width r of the tube | largest δ | relative width of [a, b] there | decided by |
|---|---|---|---|
| 1e-10 | 1.3e-23 | 1.8e-18 | HCCOH at 6.9e-5 s |
| 1e-8 | 1.3e-21 | 2.1e-16 | the same |
| 1e-7 | 1.3e-20 | 6.0e-15 | the same |
| 3e-7 | 3.8e-20 | 1.4e-13 | the same |

A trace species, far below every concentration that matters, uses up its tube, while T has used less than 1e-5 of its own. So we let the tube follow the bound: ρ_i = s max(b_i, 1e-3 of the largest b_i), with b_i the bound of |e_i| for δ = 1. This is allowed by the proof, but check_frame.py cannot read such a tube.

1 atm, with the tube that follows:

| s | largest δ | relative width of [a, b] there | width / δ | decided by |
|---|---|---|---|---|
| 1e-15 | 8.1e-16 | 1.1e-10 | 1.4e5 | all variables alike |
| 1e-14 | 6.9e-15 | 9.9e-10 | 1.4e5 | C2H4 at the end |
| 1e-13 | 2.2e-14 | 4.8e-9 | 2.2e5 | C2H4 at the end |
| 3e-13 | 1.8e-14 | 9.0e-9 | 5.0e5 | C2H4 at the end |
| 1e-12 | 4.4e-15 | 2.3e-8 | 5.2e6 | C2H4 at the end |

10 atm, the same with g = |P⁻¹| S⁻¹ G and M enclosed on every 96th subinterval only, so coarser:

| s | largest δ | relative width of [a, b] there | width / δ | decided by |
|---|---|---|---|---|
| 1e-15 | 2.0e-16 | 3.4e-11 | 1.7e5 | NO2 at 1.3e-4 s |
| 1e-14 | 2.0e-15 | 3.5e-10 | 1.7e5 | NO2 at 1.3e-4 s |
| 1e-13 | 2.0e-14 | 4.5e-9 | 2.3e5 | HO2 at the end |
| 3e-13 | 2.3e-14 | 9.5e-9 | 4.2e5 | HO2 at the end |
| 1e-12 | 8.8e-15 | 2.3e-8 | 2.6e6 | HO2 at the end |

- The largest δ is about 2e-14 in both cases, with a relative width of 5e-9 to 1e-8. A larger s does not help: the wider tube raises the growth of the bound faster than it gives room.
- The table for 1 atm is for the smaller g of section 4. With g = |P⁻¹| S⁻¹ G its numbers are the same within 2 %, so turning each column into the frame first gains almost nothing.
- We have not tested how the result depends on the choice of every 64th or 96th subinterval, nor on the 1e-3.

**Against the guess.** Near 1e-14, as guessed, but only with a tube that follows the bound. With the tube of the present certificates it is some 1e-20.

**Limitation.** For methane this method covers no change that anybody would make on purpose: 2e-14 is far below the 1.8e-11 of the digits of R, and near the rounding of double precision. What it would give is a statement that does not hang on the last digit of the arithmetic. A useful δ needs a bound that does not take absolute values direction by direction over the whole ignition.

**Cost of a certificate, estimated.** The old one took 89 CPU minutes to search and 73 to 78 to check at 1 atm. Enclosing M for five tubes takes about 68 CPU minutes for all subintervals (from the 16 enclosed here). A family needs G on every part as well, and a change of the format and of the checker for the tube. So we expect at least the old cost for each δ, and we did not start it.
