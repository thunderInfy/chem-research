# The argon join and the trial gap

| Item | Verdict | One line |
|---|---|---|
| 1. Fourth level | SOUND | The four-dimensional trial space gives a uniform upper bound without using the fifth level. |
| 2. Formula and coverage | SOUND | The fifth-level proof already covers w⁰, so the full gap costs just one τ. |
| 3. Coarse record | SOUND | Both gap pairs match exactly. All five charges and both energy ends pass directed comparisons. |
| 4. Enclosure and slack | SOUND | Zero inward tolerance. The check depends on the supplied primitive bounds. |
| 4. Universal error detection | WRONG | An omission can fit in existing outward padding, and a wrong B₀ can pass. Narrow the text. |
| 5. Previous findings | SOUND | The mathematical repairs hold. Some wording and test coverage remain incomplete. |
| 5. Regression coverage | GAP | The new tests cover the main failure cases. The stub still cannot verify a real vertex. |
| 6. Path to PROVED | SOUND | A fresh success discharges the spectral premise. Reused energy parts are explicitly trusted. |
| 7. Coarse claims | SOUND | The electronic interval and both indirect trial gap bounds survive. |
| 7. General wording and width | WRONG | Compute width from displayed ends or label it explicitly. Limit several claims in the text. |

## 1. Independent derivation of the fourth level

**SOUND. No change needed.** I wrote this derivation before reading the join, section 8 or the previous review. Use the following operators on the full plane-wave space, at fixed k. Write T for the kinetic energy and w for the exact local ionic plus Hartree potential of the supplied density s, with zero mean.

- A = T + v + P̂hP̂† uses the cut, dyadically rounded local potential v and the finite, coefficient-rounded Taylor projectors.
- Hᵥ = T + v + PhP† restores the exact infinite projectors.
- Hₛ = T + w + PhP† also restores the uncut, unrounded local potential of the same s.

The projector note's scalar rule, including coefficient error η, gives ‖A − Hᵥ‖ ≤ e. The sum of absolute Fourier errors on the retained modes plus the omitted tail bounds ‖Hₛ − Hᵥ‖ by τ, since each Fourier shift is unitary. These are uniform operator errors in Ry. The common kinetic form domain and compact resolvent survive the bounded perturbations.

For the energy frame U, S = U†U is independent of the potential. The bounds used by the energy calculation are ‖S − I‖ ≤ ε < 1 and M = U†(A − νI)U ≤ −μI with μ > 0. Here ν is one common scalar shift. Thus U has rank four. For every nonzero column vector c,

    ⟨Uc, A Uc⟩ / ‖Uc‖² ≤ ν − μ ‖c‖² / (c†Sc) ≤ ν − μ/(1+ε).

The last inequality uses the upper bound on S because the numerator of the shifted quotient is negative. Min-max on ran U and then the two norm bounds give, successively,

    λ₄(A) ≤ ν − μ/(1+ε),
    λ₄(Hᵥ) ≤ b := ν − μ/(1+ε) + e,
    λ₄(Hₛ) ≤ b + τ.

This uses neither a residual estimate nor a gap. Rotating each piece transports its trial space and operator bounds unitarily. On shared faces any incident choice works. If λ₅(Hᵥ) ≥ β′ everywhere, then λ₅(A − νI) ≥ β′ − e − ν and λ₅(Hₛ) ≥ β′ − τ. The indirect gaps certified for Hᵥ and Hₛ are therefore at least β′ − b and β′ − b − 2τ respectively. The first equals the energy denominator δ before rounding. Only one e is lost because the fifth-level hypothesis already uses exact projectors. No spin or band multiplier enters a single level. None of this identifies s with a minimizer's density.

## 2. Comparison with section 8 and `trial_gap`

**SOUND. No change needed.** Section 8 gives the equivalent orthonormalization proof. It has a stronger premise for the full potential. Class (W) in GAP.md includes w⁰ itself, the w of section 1. It also includes v. Both have zero mean and conjugate symmetry. The retained errors for v are tested against one unit, and the omitted coefficients may vanish. The cell proof pays its own allowance for the distance to the field with 40 fractional bits v′ before applying the fifth-level bound to either potential. Thus λ₅(Hₛ) ≥ β′ directly. The full gap loses only **one** energy τ. For other members of (W), use |w_G − v_G| ≤ 2⁻⁵⁶ + |w⁰_G − v_G| on retained modes and |w_G| ≤ |V_G| beyond. This verifies the extension after the proof too.

**Between points.** I traced `energy.at_points`, `frame_bounds` and `top_level` through the frame and transform routines. The cube maps onto each tetrahedron by barycentric weights 1−u, u(1−v), uv(1−w), uvw. Each coordinate of k is separately affine. In a variable of frame degree m the degrees are at most 2m for S and 2m + max(2,2d) for M. In particular `taylor.forms` adds (P̂†U)†h(P̂†U), and the code subtracts νS. The rounded coefficients define a fixed polynomial. With degree bound N, the N+1 cosine extrema nodes and endpoint half weights in `check.transform` recover the coefficients in balls without an interpolation remainder.

Subtracting I in the constant coefficient of S and summing coefficient Frobenius norms bounds ‖S − I‖ everywhere. Off-diagonal squares count twice. For M, floats only suggest a level t. Positive elimination pivots for tI − M in balls certify an upper bound at each angular grid point. For fixed unit x and coefficients Cⱼ, the i-th pure second derivative of x†Mx is bounded by Σⱼ jᵢ²‖Cⱼ‖_F. Successive linear interpolations are contractions in the supremum norm. Telescoping their errors adds at most (π/steps)² Σⱼ |j|²‖Cⱼ‖_F / 8 to the largest grid bound. Taking the supremum over x last works through crossings. The grid includes both ends. The code negates the upper endpoint of this corrected maximum, then takes the smallest μ and largest ε across all three wedges, checking μ > 0 and ε < 1. Rotations as in PROOFS §7 cover the zone. No continuity of the frame across faces is needed.

**Rounding and quantifiers.** `taylor.operator_error` includes the worst wedge, omitted rows and weighted rounding error η. The energy τ includes multiplicities and the ionic tail by enumeration and a geometric shell bound. In `join.py:293–306`, the argument called `beta` is β′. Increasing ε, e or τ or decreasing positive μ increases the upper bound. The code takes those outer endpoints, requires both tops below β′ and subtracts in fractions. `check.decimal` uses integer ceiling for λ₄ and floor for the gap. For **any** k and k′, the fifth level at k is at least the same β′ and the fourth at k′ is at most the same top for that operator. No coincident extrema are required. The exact bands are continuous on the compact zone by the common kinetic form and norm-continuous Gaussian projector columns.

## 3. Independent fraction calculation

**SOUND. No change needed.** I used the standard library alone. The numbers in the next tables are approximations for reading. The code below gives the exact rationals and checks the directions without decimal conversion. Subscripts − and + mean the two ends of `exact`, including for B₀. I used β′ = 128469/200000, ν = 72/125, μ₋ ≈ 0.06408423520849261, ε₊ ≈ 0.001803801263586296, e₊ ≈ 2.5598280541952263·10⁻¹¹ and τ₊ ≈ 1.8446011537266990·10⁻¹³. Thus μ₋/(1+ε₊) ≈ 0.063968848119424633 and β ≈ 0.06634499997440171946.

| Operator | Fourth level upper bound | Gap lower bound |
|---|---:|---:|
| A | 0.51203115188057536742 | 0.13031384809382635204 |
| Hᵥ | 0.51203115190617364796 | 0.13031384809382635204 |
| Hₛ | 0.51203115190635810808 | 0.13031384809364189192 |

Both exact triples for Hᵥ and Hₛ equal the `trial_gap` fractions, with λ₅ bounded below by 0.642345. For A the corresponding fifth-level bound is β′ − e₊. Both exact-projector pairs round out to **0.5120312 above and 0.1303138 below**. In particular both upper bounds are strictly below 0.51204.

| Charge in Ry | Rebuilt from primitive bounds | Recorded upper endpoint minus rebuilt |
|---|---:|---:|
| Residual r, below | 1.0222470851079424473e−6 | 1.124e−43 |
| Frame f, both | 1.9503736623230366171e−7 | 1.879e−45 |
| Density a in the code below, above | 1.7024742180156983510e−11 | 1.790e−49 |
| Local c, both | 1.4756809229813592396e−12 | 0 exactly |
| Projectors h, both | 2.0478624433561810074e−10 | 6.144e−49 |

The rebuilt δ equals the Hᵥ gap bound and exceeds the recorded δ₋ by about 1.24804e−38. The recorded δ₊ is about 6.63732e−39 above the rebuilt value. Only δ₋ is used for the comparison. Using the primitive bounds avoids feeding the extra width of an intermediate ball back into the comparison.

| Ry per cell | Lower | Upper |
|---|---:|---:|
| B₀ | −6.146605252943828187777593 | −6.146605252943778555962305 |
| Fraction recomputation | −6.146606470434541453282301 | −6.146605057683125656219886 |
| Saved rational endpoints | −6.146606470434541453282486 | −6.146605057683125656219701 |
| Printed outward | **−6.14660647043455** | **−6.14660505768312** |

The saved endpoints are farther out by about 1.85288457212e−22 Ry on each side. Their width is about 1.4127514157970627852e−6, and the printed width is exactly 0.00000141275143. Both are below 1.413e−6.

```python
import json
from fractions import Fraction as F
j = json.load(open('ar-coarse-join.json'))
x = {k: tuple(map(F, v)) for k,v in j['exact'].items()}
L = lambda k: x[k][0]
U = lambda k: x[k][1]
p, nu = F(j['beta_prime']), F(j['nu'])
e, tau, eps = map(U, ('e','tau','eps'))
m = L('mu')/(1+eps)
beta = p - nu - e
D = beta + m
def down(z,n):
    return F(z * 10**n // 1, 10**n)
for name, t in [('v', nu-m+e), ('w0', nu-m+e+tau)]:
    g = j['trial_gap'][name]
    assert (t,p,p-t) == tuple(F(g[k]) for k in
        ('lambda_4_at_most','lambda_5_at_least','gap_at_least'))
    assert (-down(-t,7),down(p-t,7)) == (F(g['lambda_4_decimal']),F(g['gap_decimal']))
    print(name,t,p-t)
r = 2*U('R')/((1-eps)*D)
f = 2*U('q')*U('mbar')/(1-eps)
a = (U('a')+2*U('q')*U('c_K'))**2/2
c = 8*tau
h = 8*e
lo = L('B0') - r - f - c - h
hi = U('B0') + f + a + c + h
bl,bh = F(j['lower']), F(j['upper'])
dl,dh = F(j['lower_decimal']), F(j['upper_decimal'])
assert (down(bl,14),-down(-bh,14)) == (dl,dh)
terms = dict(residual=r,frame=f,density=a,potential=c,projectors=h)
s = (U('B0')-L('B0'))/2**20+(1+abs(U('B0'))+D+sum(terms.values()))/2**90
diff = [D-L('delta'),lo-bl,bh-hi]
for k,v in terms.items():
    key, = [i for i in x if i.split()[0]==k]
    diff.append(U(key)-v)
assert all(0 <= d <= s for d in diff)
print(beta,D,terms,lo,hi)
```

This checks the arithmetic of the supplied record. The trial arrays needed to establish the primitive bounds anew were unavailable.

## 4. What `account` can certify

**SOUND for enclosure, given valid inputs. No numerical change needed.** The energy proof completes the Hartree square at s. The local substitution costs at most 2⟨Tr γ⟩τ = 8τ, and the same trace argument costs 8e for the nonlocal substitution. The spectral comparison separately costs e once in β. The common shift restores 8ν in B₀. For the lower bound the negative levels of A − ν give the minimum trace even without a pointwise trace constraint. The residual controls their sum from below. For the upper bound the orthogonal trial projection is admissible and pays the squared density distance divided by two. The frame correction is nonpositive, so charging its modulus at the upper end too is conservative.

In `join.py:258–286` β′ and ν must match, the argument tuple for the observed projector error must agree with the table, and the exact pairs for e and τ must match the observed objects. The code checks the order of pairs, signs, ε₊ < 1 and β > 0. Taking R₊, q₊, m̄₊, a₊ and c_K₊ maximizes the numerators, including the squared one. Taking μ₋, ε₊, e₊ minimizes δ and taking ε₊ minimizes 1−ε. Thus the independent positive charges in section 3 suffice. The literal 8 in the two field charges is independent of `energy.check`'s electron count.

Let [l,u] be the fraction recomputation and [L,H] the saved interval. With D and charges as in section 3, the tolerance is exactly

    s = (B₀₊ − B₀₋)/2²⁰ + (1 + |B₀₊| + D + r + f + a + c + h)/2⁹⁰.

Here s ≈ 4.7332593395e−20 Ry. The tests require D−s ≤ δ₋ ≤ D and y ≤ recorded upper charge ≤ y+s for each rebuilt charge y. Independently they require

    l−s ≤ L ≤ l ≤ u ≤ H ≤ u+s,
    L−10⁻¹⁴ ≤ printed lower ≤ L,     H ≤ printed upper ≤ H+10⁻¹⁴.

Consequently **no inward error at all** is allowed relative to the rebuilt interval. The unused sides of the balls need no such comparison. An unnecessarily wide primitive ball may lead to rejection, which is safe. Slack is a rejection threshold. It is never added to or subtracted from an endpoint for printing. Decimal rounding here adds about 8.547e−15 below and 5.656e−15 above.

**Detection on these numbers.** Omitting e from β raises D by about 2.56e−11, doubling it lowers D by that much. Even the residual alone changes by about 2.008e−16. Dropping or doubling either 8e or 8τ, or substituting 2 or 1 for 8 there, changes a term or an end by much more than the slack and the existing padding. These isolated changes fail. The checks on individual terms help even where the sum would hide a cancellation. There is no independent rederivation of the gap half's allowance from its cell arithmetic here. `member` checks the actual potential difference against that allowance and checks only a lower bound on what the energy τ must cover.

**WRONG as a universal claim of detecting omissions. Text change in §8.** Suppose the correct upper end was rounded out by p with 0 < p ≤ s. An end-only omission of size p/2 still passes if the term table stays correct and the decimal is rounded from the new end. For a concrete scale, let B₀ have width 2⁻²⁰, making s at least 2⁻⁴⁰. With outward padding p = 2⁻⁴², dropping an end-only contribution of 2⁻⁴³ leaves 2⁻⁴³ of padding. A doubled charge that fits the outward tolerance can pass too. These examples preserve containment. The checks constrain the net numbers. They cannot identify every operation that produced them. Say that an end on the unsafe side always fails and excess beyond s always fails.

**Limit of independence.** A wrong 2n in B₀ is different. Replace 8ν there by 2ν and translate the B₀ pair, both ends and their decimals consistently by −6ν = −3.456 Ry. The same comparisons pass on the coarse data, with a negligible change to s. The resulting interval is disjoint from the valid one. The gap is unchanged. This refutes independent verification of every factor of 2n. The supplied `energy.check` actually uses 2n = 8. A check against that error would need a program change, for example retaining the unshifted trace contribution and ‖s‖²_h separately and rebuilding B₀. No such change is needed for the stated check of the additions. Likewise invalid primitive inputs can defeat any absolute accuracy claim, even by much more than s.

## 5. Disposition of the earlier review

I first read `reading-join.md` after writing sections 1–4. Its positive conclusions about the model, charge accounting, integration and fresh cell loop stand. I found no new error in the coarse interval or gap from the repairs. The following separates changes to the proof, to the checks and to the wording.

### Earlier §§1–6, including the findings carried over in §6

| Earlier point | Status and verdict | Evidence and remaining change |
|---|---|---|
| §§1–2, spectral transfer and energy | Stands, SOUND | Section 8 distinguishes v′, v and w⁰. The two uses of e and the two different local allowances are correct. No change. |
| §3, short decimal balls could miss e and 8τ | Repaired, SOUND | Exact midpoint ± radius pairs, one-sided comparisons, independent charges and decimal checks replace overlap. See §§3–4 here for the remaining limit on the text. |
| §§3–4, a consistently shortened result or +∞ could fool the extra check | Repaired, SOUND | `proved` reconstructs the mesh and L, requires 3m³ calls and corresponding ordered rows, rejects failed keys and requires finite positive margins. The actual driver is still essential. |
| §3, equality of data versus the strength of the diagnostics | Partly repaired, SOUND for this program | The full energy hypothesis string and decimal endpoints are checked. Live references, summary comparisons, the gap verdict prefix and the centre-only comparison remain. They cannot verify substitute code. Keep that qualification. |
| §§5.1–2, energy, shift, residual, full convolution and density correction | Stands, SOUND | Read B² in the compression as (BY)†BY on the stated domain. Positivity of the finite rank majorant gives the trace bound. Cyclicity gives Tr F² for the trial density correction. No numerical change. |
| §5.3 and §6, propagation through three rounded products | Repaired, SOUND | PROOFS §3 carries D = (257²+257+1)2⁻¹⁰⁷⁵ into the inversion of the relative error and uses ≤ at zero. The table docstring points to that argument. |
| §5.4 and §6, squares, count and underflow | Repaired, SOUND | §4 now distinguishes 468,645 squares from the upper count 937,295. The inverse factor multiplies the sum including the absolute allowance. The zero float square of 2⁻⁶⁰⁰ is covered. |
| §5.5 and §6, scalar strictness, angular grid and degrees | Repaired, SOUND | `top_level` now promises ≥ including the scalar zero case. See §2 above for interpolation. The matrix degrees, one X per wedge and quadrature orders suffice, as detailed below. |
| §5.6, strict high-part bound, rank of Z and support | Repaired, SOUND | T = −2⁶²+1 gives H = −2³⁸ and 2¹⁰ equal high parts can attain magnitude 2⁴⁸. Text and code comment now allow equality. Fewer columns of Z are allowed. The sum for c_K is explicitly restricted to 0 < ‖G‖ ≤ 2K. |
| §5.7 and §6, symmetry and polynomial tests | Stands, SOUND | Rotation is a definition on the images, with X kept in band coordinates. Group averaging precedes the density norm. README limits the numerical comparisons to the scalars and one M entry. |
| §6, tail and coefficientwise test | Stands, SOUND | Negative charge and nonpositive radius are refused in the tail. The shell count and size ratios decrease and their product is checked below 1/2. Every inner star is checked and `member` checks actual coefficients again. |
| §6, energy convention, FFT, arithmetic and dependence on ν | Stands, SOUND | The omitted constants, integer convolution, ordinary dot products and distinction between the best μ and the recomputed bound are clear. For fixed ε the shift changes −M by tS. No change. |
| §6, shape, X and restart identity | Partly repaired, SOUND under the state assumption | Keying includes shapes and settings, hexadecimal X is retained, Gauss parts are tied to its digest, and README now warns about different v and Taylor tables. One contradictory sentence remains in Degrees. Text only. |

For the coarse quadrature, write b = max(2,2d). The H image has degree at most m+b in one coordinate and UX at most 3m+2. Squaring the residual gives at most max(2m+2b,6m+4), which also covers 4m+b in the energy and 4m in the density and q. At m = 8,6,4 and d = 9, adding 2,1,0 from the tetrahedral Jacobian gives 54,49,44. The 28,25,23 point rules integrate through 55,49,45. The normalized Jacobian is 6u²v on the unit cube, with the extra factor 1/8 for the three changes of variable. The 35,31,27 cosine nodes suffice for the unintegrated compression.

I checked the Taylor constants in rational arithmetic. With u = 2⁻⁵³ and R₀ as in PROOFS §3, R₀/(1−u)³ < 12u, the full additive expression is below 2⁻¹⁵⁰ and (12u+(1+u)³−1)/(1−u)³ < 16u. The implemented 32u and 2⁻¹⁴⁰ allow both. In the density calculation the high and low parts are combined in Python integers. The old strict inequality had no effect on the result.

In the local products, `core.grams` includes rows outside the trial sphere. The box and enlarged sphere contain every possible sum of a trial and a potential vector. In both Gram calculations the rounded local convolution has a norm error bounded by 2⁻⁵⁹ times the square root of the row count. The limb product limit is 2⁴⁰ and at most 2¹³ products enter a chunk, so every conventional partial sum is exact in binary64. At most 256 chunks fit the tested integer accumulation. In `taylor.forms`, writing Y = P̂†U and Z = hY, the extra squared norm is the Frobenius inner product of 2P̂†H_loc U + (P̂†P̂)Z with Z. The shift then uses the unshifted trace. These are the products needed for the residual.

### Earlier §7, the behavioral tests

**GAP in coverage, partly repaired. Test changes only if that coverage is wanted.** The proof of the remaining facts follows from the call sites in §6 below. A test comparing hashes checks which source was recorded. It cannot substitute for a test of behavior.

- **Repaired.** `test_every_call_of_a_cell` observes the actual arguments including β′, L, η and both cutoffs for m = 1,2 against separately written subdivisions. `test_a_mesh_that_is_not_the_region` tries a consistent truncation, repeats, swaps, renumbering, another cell, another L, a failed marker, infinity and a shortened generator. Earlier failure and bad-margin tests remain.
- **Repaired.** The watched density arguments are now perturbed while the return value stays correct. New tests change the three arguments to the projector error separately, the reported band count, hypothesis, digest and crystal. The account is exercised on the small run and the actual coarse fractions, including charges, moved ends with matching decimals, and incorrect decimals alone. Tests also cover the trial gap, upward formatting, record aliases, usage and state warnings. The record comparison now includes `exact`, hence R and q.
- **Still there.** The automatic stub at lines 34–37 still accepts one fake vertex at β′ = 63. It cannot test a missing fourth vertex, a wrong α inside the real cell or the numerical proof. Observing actual calls cures the earlier blind spot about the arguments reaching the stub. It leaves the internal tests of the real cell to other work. A regression test could track all four calls of `vertex` with a common T and fail each in turn.
- **Still there in part.** There is no isolated challenge for every input type, byte order, limit, lattice and scale equality, identity of the crystal or ion, band conjunct, star shape, constant-term shape, duplicate vector, extra gap row, or the exact annulus in the τ check. The length equality at `join.py:207` is tautological after successful lookup. Inclusion, uniqueness and the actual lattice construction do the work. A same-size duplicate and a τ just below the partial sum would help.
- **Still there in part.** The late v edit fails membership itself. It does not isolate summary equality, the second `proved`, late projector edits or the exact number of watched calls. Several independent positivity, sign and order checks, the real verdict's arguments and the record's full statement, Gauss orders and geometry are not separately challenged. A test moving an end inward by less than slack across the reconstructed boundary would be especially useful. None of these omissions supplies an input switch.

### Earlier §8, point by point

| Point | Status and verdict | Change still needed |
|---|---|---|
| 1. Fourth-level disclaimer | Repaired, SOUND | The joint implication, distinct k and scope of the trial result are now given. The separate exact-H bound is unused in the energy calculation. No change to the result. |
| 2. Definition of H and assumptions | Repaired, SOUND | The statement includes the operator, cutoff, units, exact projectors, A1–A5 and Taylor arithmetic. The reader-history claim and test requiring it are gone from the output. Date historical statements in the documents if retained. |
| 3. Comparisons and rounding | Partly repaired, WRONG in one remaining assurance | The cut of v′, one-unit rule, self-adjointness, construction of the root and retained rows are clear. Overlap still need not detect another h. See §7. Text only. |
| 4. Power of the account and projector display | Partly repaired, SOUND for these values | `upward` divides in decimal with ceiling before formatting to the same precision. The earlier downward display example is fixed. Narrow the universal detection claim as in §4. Text only. |
| 5. Numerical descriptions | Largely repaired, SOUND for the record | β includes −e, the W margin and width are bounded, B₀ display radius and individual charges distinguished, q orders called sufficient, and the direct density and B₀ discrepancies acknowledged. The displayed 8³ value exceeds the upper decimal by 1.6768312e−7. See §7 for qualifications. |
| 6. Atom count and old guard | Repaired, SOUND | README includes the tail and one-site restrictions and the scaled-frame example. S = I/4 gives one-spin charge 7/4, so the old guard need not fail. The docstring speaks of a charge near four. |
| 7. Randomness, X and lost work | Partly repaired, WRONG in Degrees | The random modular check, lack of a bitwise guarantee, repeated work, state trust and empty-directory practice are now described. The X provenance claim remains false. Text only. |
| 8. Commands | Partly repaired, WRONG as a guarantee about writes | Early stop, help, crashes, link aliases, initial write test, thread timing and GiB on a KiB-reporting system are addressed. A later write can fail. See §7. |
| 9. Common data | Repaired, SOUND for this contract | GAP.md now distinguishes the rule from mathematical necessity and notes digest limitations. A different field needs a proved uniform spectral surplus sufficient for the transfer. A W margin alone is insufficient. |

The earlier review's execution and provenance limitations still apply. I checked all eleven source digests against this record using the supplied copies. They match. I could not compare the separate energy record, authenticate a previous run or inspect the trial itself.

## 6. Can a bad join reach PROVED?

**SOUND for the supplied single-process command under its stated assumptions.** I found no path from the trial or ordinary command choices to an unconditional joined verdict with a failed or missing gap cell, different data or an outstanding fifth-level hypothesis. A restart can print a **conditional** PROVED. A gap-only progress line can precede a failed energy calculation. Neither is an unconditional energy verdict.

**Cover and computation.** `gap_half` uses the same limits and cell routine as the full standalone run. It fixes η = 3/100, cutoffs 15 and 62 Ry and C₂ = 1.9124496. It has no selection or resume option for the gap. For 1 ≤ m ≤ 12, `gap_cells.check` uses exact nondegeneracy, containment and pairing of internal faces with opposite vertices on different sides. A segment in the interior avoiding the finitely many edges cannot leave the union across such a face. Closedness adds the boundary. Choosing a shortest reciprocal translate and sorting its absolute coordinates gives the sector covered by the wedges. This proves coverage independently of the cell count. The loss bound follows from Σᵢ<ⱼ tᵢtⱼ ≤ 3/8 for four barycentric weights.

In `gap.py:39–123` curvature is certified against the requested constant. The block selection is free. The exact minima at the vertices and the reverse triangle bound outside R cover all discarded waves. For each cell the threshold is

    α = β′ + τ_gap + (1+C₂/2) L (2π/a)².

It enters c and both diagonal blocks. The Cholesky construction proves h positive. The full projector Gram enclosure minus the retained Gram bounds the omitted block, including infinitely many rows. The full local convolution square minus the finite block square keeps every path through Q. With c rounded down and checked positive, −E/c only decreases the form since E is positive semidefinite. One fixed T with at most four columns is used at all four vertices, including the one used to choose T. A positive lower bound for F − sI_J via the norm of its Cholesky residual proves the I block positive and the Schur complement ≥ s. This is Lemma 7 with the exact auxiliary solution of the block system. The floating eigenvalue and factor guesses need no accuracy assumption. The residual enclosure does require the stated arithmetic. The reported W margin cannot simply be added to β′. For instance the matrix with rows (2,1) and (1,1) has Schur complement 1 but smallest eigenvalue (3−√5)/2.

The argument first extends the resulting bound β′ + τ_gap for the symmetric v′ to all k. Only then use the uniform norm estimate to pass to each w in (W), since such a w need not have cubic symmetry. For example, one may perturb just one inner pair ±G. Reversing those steps without rotating the perturbation would leave a hole.

**Failure handling.** The join propagates a cell exception immediately. `gap.verdict` rejects failed rows, nonfinite or nonpositive margins and incomplete indices. Before and after the energy half, `proved` checks the prefix, regenerated cover, count, list of (wedge, tetrahedron, L), row indices, names, ordered corners, failure flags and finite positive margins. The stored call list is filled just before each call. That list alone cannot establish what happened inside the call. The loop itself passes exactly those corners and L and the same β′ each time. The standalone command can continue after failures or return PART. Neither behavior can give a joined success. A zero reported margin is refused even if the mathematical inequality would allow equality.

**Same operator.** One read by `check.load` supplies both decoders. No previous result file supplies a verdict. The gap trial copies the little-endian decoded s and marks it read-only. The scalar Unicode crystal requirement is enforced by the energy reader even though the join's initial density decoder checks its string value only. The star order comes from the first representatives in the same reduced lattice. With the Cartesian basis B of `gm.RECIPROCAL`, gB gives precisely the equal-parity triples, with inverse given by half sums of pairs. BBᵀ is the energy metric. The 48 signed permutations are all the lattice isometries, since they preserve the lattice and every isometry permutes its eight shortest vectors, the vertices of a cube. Their reduced matrices occur in `core.group` since each basis vector maps to a shortest vector with reduced entries in {−1,0,1}.

The watcher sees the actual reads, potential, Taylor table and error call. It restores the functions even on exceptions. The two comparisons use nq, star integers and expanded fields, the metric, volume, site, ion, scales, channel data, h and band count. `member` aligns vectors, tests v for (W) and compares directly with the v′ used in the cells. The shift of the v′ integers is by 56−40 bits in Python integers. The one-site formulas give the same local multiplier and 8π/(Ω‖G‖²). In the nonlocal columns, after the common Gaussian and normalization, the factors for a channel of radius r are 1, 2(3−‖y‖²)/√15 for s and √2 yⱼ for p, with y = r(G+k). These agree in `gm.rows` and the Taylor recurrence. The common p phase cancels. Both use the negative off-diagonal s coupling and the factor two from Hartree to Ry. Agreement at W/2 alone would leave every nonconstant coefficient unchecked.

The same pot and table feed the Gram matrices, overlaps and forms, with the same pot used for the density and endpoints. The energy call receives the same rational β′, no deliberate-error switches, and tests β > 0. The pair of final checks also requires the exact assumed sentence and matching argon density digest. The proof uses the data flow and the integer checks. The digest, the two formatted summaries and a prefix match could not establish this on their own. The program never accepts a user-supplied `Half`.

**State exception.** Grid and integral parts are trusted if read. The key includes array names, types, shapes and bytes via digests, source hashes, ν, degree, reach, steps and test switches. β′ affects none of those slices. Stored v and Taylor integers are not independently matched to the current computation. For instance, increasing a saved Gauss energy contribution by 1 with mass, density and X tag unchanged shifts B₀ and both ends by twice the wedge share. All addition checks can still pass. The interval can then be false while the gap survives. A bad stored M grid could also spoil μ and the fourth-level proof. Such inputs violate the printed condition. They cannot bypass the fresh fifth-level checks. `Store.read` lists reused parts, and the statement qualifies the result. No state reads are reported here. No program change is needed for that conditional contract. Recomputing or verifying those parts would be required for an unconditional restart.

**Checks on this record.** I converted the ordered corners back to rational barycentric coordinates in their named wedges. Taking twice the three successive tail sums gives the integer simplex paths at m = 2. Each wedge has the same eight paths in order. Their starts and coordinate increment orders (numbered 0,1,2) are 000/012, 100/012, 100/102, 100/120, 110/012, 110/021, 110/201 and 111/012. The volumes sum to the respective wedges, whose zone shares are 3/8, 3/8 and 1/4. I get 18 points, L = 15/128, 24 indexed cells and 96 vertex entries with finite positive c, A lower bound and margin. The minima agree with the rows, with overall margin 0.02004632167518139 and minimum c 9.62554637305595. Enumerating equal-parity triples gives 29,363, 39,597 and 93,729 waves including zero at 19, 21 and 28 respectively, and 1,052 nonzero stars at 21. These checks establish consistency of the report. They do not recalculate the vertex matrices.

## 7. Claims to narrow or correct

**SOUND for the principal result.** Under the stated paper and arithmetic assumptions I accept the implication of a successful fresh run for fcc argon at 10.04 bohr, GTH-PADE-q8, four occupied bands and eight electrons, reduced Hartree–Fock without exchange or correlation, over the whole zone. The reported bounds are

    −6.14660647043455 ≤ E ≤ −6.14660505768312 Ry per primitive cell,
    λ₄(k) ≤ 0.5120312 Ry,     λ₅(k) − λ₄(k′) ≥ 0.1303138 Ry for all k,k′.

E has the zero modes specified in PROOFS §1 and excludes both additive constants. The spectral bounds hold for each of the two trial fields with exact projectors. They supply no lower endpoint for λ₄, no location of an extremum and no conclusion about the minimizing density. The following corrections leave those results intact.

### Printed statement

**WRONG if “width at most … rounding included” refers to the interval on that line. Program output change.** `join.py:341` takes the difference of the rational endpoints. Its upward formatting bounds that difference. Printing the endpoints separately can add up to two units in their last decimal place. For example, the dyadics −6 ± 2⁻⁴⁰ have width about 1.8189894e−12, which formats upward to 1.819e−12. Their outward 14-place decimals have width 1.820e−12.

There is also an example using the coarse primitive bounds. We may weaken β′ to 0.642313318741. Keeping the inputs of §3, replace D by D′ = D + 0.642313318741 − 0.642345 and the lower end by lo + r − rD/D′. The upper stays fixed. The rebuilt width is about 1.412999999893045e−6. Even two outward slacks leave it below 1.413e−6. The outward decimal ends are −6.14660647068313 and −6.14660505768312, of width **1.41300001e−6**. I obtained this example by fraction arithmetic without rerunning the cells. The current test in `test_gaproute_join.py:88–89` compares only the rational width. Use `upward(Fr(out["upper_decimal"]) - Fr(out["lower_decimal"]), 4)` and test the displayed difference, or explicitly label the bound as applying to the saved rational interval. No endpoint or gap computation needs changing.

**SOUND in context. Clarify scope and state in the output text.** “With v neither cut nor rounded” should name w⁰ and repeat ≤ for λ₄ and ≥ for the gap. Put the restart condition before both pairs of bounds so it cannot appear to qualify just the second. The fifth-level statement stands independently. In all three texts prefer “This does not establish the gap at a self-consistent minimizer.” The calculation gives no basis for excluding accidental equality either. “Not used for the interval” is correct for the separate trial gap assertion. The sign of the compression and the same numerical δ are essential in the energy proof.

### PROOFS §8

- **GAP if (E) is read as an implication from λ₅ alone. Text only.** Say explicitly that all other energy checks have succeeded and the state and arithmetic premises hold. To connect §1 to §2, for any finite-energy competitor add and subtract the trial Hartree field. Its energy is

      8ν + 2⟨Tr (A−ν)γ⟩ − ‖s‖²_h/2 + ‖ρ−s‖²_h/2
         + 2⟨Tr [(w⁰−v) + (PhP†−P̂hP̂†)]γ⟩.

  Expanding the square cancels the inserted cross term. The last line is bounded in modulus by 8(τ+e) by positivity and the mean trace. Drop the square below and bound it for the trial projection above. This supplies the link under those hypotheses. A fifth-level bound alone, for instance with U = 0, cannot justify the frame inversion.
- **WRONG as a diagnostic guarantee. Text only.** Lines 218–224 should specify δ₋ and the upper charge endpoints. Use the actual slack in §4, including 1 and the modulus of the upper B₀ endpoint. It limits the allowed outward discrepancy. No estimate of the actual ball rounding follows from the formula alone. Remove “however small” for missing terms. The counterexample in §4 applies. The coarse examples are valid.
- **WRONG as a claim about every other h. Text only.** At lines 228–230 “would notice another h” should say “rejects disjoint enclosures.” A product entry enclosed by [1−r,1+r] can meet 1 even when its intended value is 1+r/2. The exact table comparison and constructive Cholesky proof do the mathematical work. Also say shared errors **can** escape. Some shared changes, such as changing both band counts to three, still fail the literal four check. The two implementations share channel data and some lattice code. The column functions in reciprocal space are implemented separately.
- **SOUND with a clarification, text only.** The gap allowance covers the full class including the tail. The row about v′ should avoid implying that v′ is obtained by rounding v. They are two roundings from w⁰. The distance test uses the already proved raised bound for v′. The λ₄ result is a one-sided enclosure, so “no enclosure” is clearer as “no two-sided enclosure.”

### README

- **WRONG if the one-unit statement includes every mode. Text only.** Lines 12–14 and 93 should say “on retained nonzero modes.” Even in this record, m = (29,13,11) has squared length 1131 > 1126. There v is zero and the full coefficient has magnitude greater than 2⁻⁵⁶. Indeed x = 1131(2π/10.04)² < 444, so 0.08x < 35.6. Using exp(35.6) < 3·10¹⁵ (already (2.72)¹⁷⁸ < (3·10¹⁵)⁵), the Gaussian term alone gives more than 2·14·0.4³·7.1/(254·3·10¹⁵) > 2⁻⁵⁶. Both ionic terms have the same sign. The omitted tail is paid correctly. The retained maximum 0.49943 is for display. The centre check in the record actually reports an upper bound 2.83e−17 on the retained rows, stronger and more specific than “about 2.9e−17 … without an error bound.”
- **GAP in notation, text only.** At lines 172–183 define the products with A − ν, reserving H for the exact-projector fibre introduced at the beginning. Use the Frobenius norm in R and q, the h-norm for s, and define σ as the density of U(2I−S)U† with spin and group averaging. The distinction matters. For example the squared operator norm of I₄ is 1 while its squared Frobenius norm is 4. In the squared-shift identity at line 276, M there must be the unshifted compression. The program uses these conventions. The p projector means one radial projector with three angular columns.
- **WRONG about X verification. Text only.** Lines 212–214 conflict with lines 316–320. Delete the claim about proving that X belongs to the grid values. A finite zero polynomial of the right shape passes without Gauss parts even when the grid gives a nonzero M. Missing X is regenerated if no Gauss parts exist. With stored integrals the X digest must match. This is enough for the proof because one bounded-degree X works throughout the wedge. “Any X” in the mathematical estimate does not remove the degree restriction in quadrature.
- **WRONG as unconditional reproducibility and usage promises. Text only unless stronger I/O behavior is wanted.** Lines 155–161 describe observations. Run times could repeat, different bytes can encode the same density, and a new trial can fail. A new interval need not be only slightly different. At lines 313–314 an initial write tests the path and itself writes a placeholder. A full filesystem during the final larger write can give an uncaught exception after computation. Direct aliases of the trial are refused before that initial write. Say which errors are caught initially. To guarantee handling later failures, change the final writes in the programs. Historical readership, thread counts, empty directories and timings are reports outside the mathematical proof.
- **WRONG as exact bounds, text only.** Lines 22 and 43–47 should distinguish estimates, exact parameters and directed bounds. For instance the recorded m̄ is about 1.970351915. The display 1.9704 rounds up but the later “proves 1.97” rounds down and needs “about.” The 8³ discrepancy bound at lines 63–64 holds for the displayed value taken literally. Rounding an underlying float to nine decimals can hide almost 5e−10, larger than the 8.312e−11 margin over 1.676e−7. For example −6.1466048904 prints the same but is only 1.6728312e−7 above the upper decimal. Specify the displayed number or use the unrounded float. The 18 × 13 × 9 rule is exact for integrating the polynomial in exact arithmetic, which does not certify the float evaluation.

**Limits.** I read only the supplied materials and worked alone. I ran standard-library checks on the record, source digests, mesh, counts, rounding and inequalities. I did not run the project, its tests or the unavailable trial. I could not verify its bytes, density, generating history, numerical libraries, ball computations or actual execution, or check against an external pseudopotential table. The record is sufficient for the arithmetic comparisons here. It cannot by itself prove the operator estimates or certify the computation that supplied them.
