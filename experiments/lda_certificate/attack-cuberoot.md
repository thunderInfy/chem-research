| Claim | Verdict | Scope, counterexample or repair |
|---|---|---|
| The printed and saved PROVED numbers enclose the quantities for every valid declared input | **FALSE** | A constant with 400 nines after the decimal point gives a positive discrepancy printed as zero. Keep directed decimals as decimal text through output. |
| `prove` checks the supplied Fourier polynomial, including hostile wave lists | **FALSE** | Doubling three waves can leave both modular checks satisfied and change a zero discrepancy into a nonzero one. Missing negatives can pass too. Require unique, inversion-closed indices. The file reader generates its own indices. |
| Input validation is sufficient for an unconditional statement about the declared polynomial | **HOLDS AFTER REPAIR** | Reject negative error radii and coercions of noninteger stars, require exact input numbers and validate the array types and indices. |
| Frame mode's source text gives an upper bound on the frame defect | **FALSE** | A constant frame of amplitude 1023/1024 gives 0.001952171325… displayed as “at most 0.001952”. Round upward. |
| Literal cutoff, epsilon labels and unrestricted “largest eps” | **HOLDS AFTER REPAIR** | Use a certified shell comparison if the cutoff is promised, keep exact epsilon labels, specify the finite search set and report failure on that set only. |
| Whole-cell range of p, symmetry reduction, maximum discrepancy, squared integral and density lower bound | **HOLDS** | Internal bounds for correctly decoded inputs, nonnegative error, distinct even Fourier data and safe index arithmetic. |
| Exact square, cube and weighted convolutions | **HOLDS** | Same domain. No silent coefficient-slot overflow found. |
| Weighted integral, two simpler bounds, reciprocal lattice sum and all three internal error lists | **HOLDS** | Under the stated density and frame hypotheses. The energy list covers exchange alone. |
| Frame mode's rational pointwise `sup_error` | **HOLDS** | For the FCC frame extended by the crystal group, under the arithmetic assumptions below. The rounded console summary need not be outward. |
| Lemma 2, (6), and both sides of (7) | **HOLDS** | With the note's hypotheses and zero-mode-free Hartree convention. No extra linear exchange term in (7). |
| Execution of the actual NumPy/FLINT programs and the particular frame certificate | **NOT DECIDED** | NumPy and python-flint are both absent. The frame archive and the LDA generator dependencies were not supplied. |

## Faults and reproductions

Line numbers refer to the supplied copies. The counterexamples below are source-level deductions with independent arithmetic checks. I did not run the two entry points. I used Python 3.12.3 with its standard library, including exact integers, fractions and decimal arithmetic. I did not install or look up anything.

### 1. A valid declared polynomial gives a false zero upper bound

Use this recipe for the JSON, then use Q = 0 and grid size 4. The star list has one integer.

```python
dict(crystal="fcc", pairs=1, bound=0, stars=[1],
     unit="0." + "9"*400, sup_error="0", source="constant")
```

The exact constant is \(1-10^{-400}\). Conversion for the proposal gives 1. The constant FFT, cube root and cut give \(p=1\), and \(w=t=1\). In `difference` the coefficient rounds to \(2^{132}\), leaving zero stored difference and exactly \(10^{-400}\) in the error allowance. All positivity, power and budget tests have room. In particular the two true quantities are

\[
\max|\tilde d|=10^{-400},\qquad \int\tilde d^2=101.306\,10^{-800}.
\]

Both become **0** in the bound column and in the record. So does the strictly positive weighted integral. These polynomial claims do not require a physical frame or a particular charge. A normalized variant uses \(p=10\), \(N=50653\), and `unit="999."+ "9"*400`. Take N orthonormal plane waves and scale the frame by \(\sqrt{1+10^{-201.5}}\). Then \(\rho=1000\) and \(\tilde\rho=1000-10^{-400}\).

The bad step is `cuberoot.py:393–396`. Converting the exact dyadic endpoint to a fraction and dividing in a directed decimal context works. The final nearest binary64 conversion discards that guarantee. I checked that even the upward four-digit decimals `1E-400` and `1.014E-798` convert to 0. This failure survives any small interval inflation. At ordinary scales formatting again to four digits generally recovers the intended decimal. A binary float used directly by a consumer can still be on the wrong side. For instance binary64 `1e-6` is below the decimal rational. Write the directed decimal itself, preferably as a string with a documented exact interpretation, and preserve the exact input error fraction at line 469. Refuse unrepresentable exponents if necessary. The internal comparison with LIMIT precedes this fault.

### 2. An incorrect polynomial can pass the power checks

This concerns direct calls, since `load` and the CLI construct unique lattice points. Use FCC, \(e=(1,0,0)\), signed int64 arrays, and

```text
A = 34469578591       B = -89207169
g = [0, e, -e, 0, e, -e]       a = [A, B, B, A, B, B]
p0 = (A + 2 B cos(2 pi x1)) / 2^44
```

Use grid 16. Supply \(\tilde\rho=p_0^3\) directly as a Density with zero error, unit \(2^{-132}\), waves 0 and ±e, ±2e, ±3e. Its four integers by absolute frequency are \(A^3+6AB^2, 3B(A^2+B^2),3AB^2,B^3\). All duplicate entries agree, so the evenness test passes. The Fourier sum is \(2p_0\). Both `Box.fill` and the packed assignment in `powers` store just one copy. The bend counts both but is only \(3.91\,10^{-7}\), versus \(\min p_0=0.0019492270\). The slot guard passes. The reciprocal proposal also samples the sum of both copies, so its coefficients are approximately half those for \(1/p_0\). Using a direct 128-point reciprocal sum I obtained weight integers 4384090491791 and 11346089418 at 0 and ±e, giving t = 0.49999328 against the stored single copy.

The fixed check at lines 205–212 cannot distinguish the two in this example. Python's seed 1 gives first coordinate \(z=1312494765889401335\). I verified exactly, for \(P=2^{61}-1\),

\[
(z+z^{-1})\bmod P=1224316854527655591,\qquad A+B(z+z^{-1})=0\pmod P.
\]

Thus the one-copy and two-copy residues and both their powers are zero. The reported discrepancy is zero. The actual discrepancy is \(7p_0^3\), and even the reported upper bound for p is too small. Repeated indices cause the failure. The packing itself has ample carry margin. Density duplicates behave differently. The dictionary in `difference` subtracts each occurrence, which adds equal duplicates consistently if the sum is even. Unequal multiplicities can defeat the per-entry evenness test.

There is also a missing-wave bug. In `half_turn` a hole in the lookup table maps to **index 0**. With `g=[e,0]` and `a=[1,2**44]`, the missing −e maps to e and the constant maps to itself. The polynomial is complex, the evenness test passes, and ordinary Laurent powers pass the modular check. For density 1 the discrepancy is tiny enough for the budget. A real lower bound on this complex p is meaningless. Interpreting the series as cosines instead does not justify multiplying its one-sided coefficients as Laurent coefficients.

Require unique triples, explicit membership of every negative, identical coefficients at opposite triples and matching lengths for both inputs. Use a sentinel outside the index range. Reject narrow or unsigned array types or convert after range checks. In particular `g*g` is evaluated before summing in `bend`. Recompute index ranges in Python integers before array operations. Ordinary unequal opposite coefficients on complete lists fail the existing checks. Omitting both members of a pair just sets both coefficients to zero.

### 3. Malformed inputs and labels

* **Negative radius.** With the constant example above changed to `unit=str(2**60-1)+"/"+str(2**60)` and `sup_error="-3/"+str(2**62)`, the proposal is 1. Write \(d=2^{-60}\). The stored discrepancy is d and the code adds \(-3d/4\) to the norm allowances. It bounds the maximum by \(d/4\) and the squared integral by \(\Omega d^2/16\), up to interval rounding. The declared polynomial violates both. No density satisfies a negative error promise, so this is an unchecked invalid input, distinct from the first counterexample. `upper` taking an absolute value after the addition does not fix it.
* **Parsing.** Lines 75–87 check star count but `int` silently truncates, for example `stars=[1.5]` to `[1]`. A JSON numeric `unit` or `sup_error` passes through binary64 before `Fraction`. A positive numeric radius `1e-400` becomes zero. The writers use strings for fractions and integer stars. Enforce that format, reject nonfinite and duplicate JSON fields, require nonnegative integer shell bounds, positive integer pairs, nonnegative radius and a positive grid size. There is no check that N and the density are physically compatible. The printed frame assumption matters.
* **Frame defect.** At `cuberoot_input.py:127` an upper endpoint goes through nearest float and `.4g`. Take one constant unit plane-wave column, one band and constant frame coefficient 1023/1024 on every wedge. Then \(\|F\|=2047/1048576\). The Chebyshev bound for a constant is exact up to ball slack, far below the rounding gap. The source string understates this defect. This example can use nk=1, nq=3, a zero potential-density star, shift 0 and column integer \(2^{34}\). It does not require a physical gap test. The `.3g` summary of the radius at line 44 is also nearest. The saved rational radius uses a different calculation. Save an exact upward defect separately.
* **Cutoff.** The float at line 442 chooses the support. For Q = 3.7010499726399164 the FCC shell 19 begins at 3.70104997263991647633… . I get \(Q^2/\mathrm{float}(\kappa)=19.0\) in binary64 even though both the decimal and its binary64 value lie below the shell. The exact arithmetic subsequently checks the selected polynomial. An exact cutoff claim requires comparing a rational Q squared against enclosed shell energies. Save the selected indices and integer coefficients for independent reuse.
* **Epsilon.** The custom row uses the exact fraction internally but only six significant digits in its label. For example 0.9999999 prints as 1. The JSON lists omit the custom row unless it is a default. `largest_eps` only tries \(j10^{-k-1}\) for \(10\le j\le99,1\le k\le6\), with \(\epsilon<1/2\), and requires strict inequality. For constant p=100, declared density \(10^6\), N=50653000, the residual at \(10^{-6}\) is about 0.04135 Ha and at \(10^{-8}\) about 0.000004135 Ha. The whole allowance is 0.0001581 Ha. The search returns None although smaller two-digit choices work. Even a successful result certifies only the specified contribution to the budget.

## Derivations and arithmetic checks

### Range, metric and symmetry

I first considered a Taylor expansion at a true extremum. For FCC let \(a=7.4\), \(M=4I-\mathbf1\mathbf1^T\), \(M^{-1}=(I+\mathbf1\mathbf1^T)/4\). The squared real-space distance for reduced displacement u is \(a^2u^TM^{-1}u\). The grid is the even-sum integer lattice scaled by \(a/(2m)\). Its covering radius is \(a/(2m)\). Indeed round in Cartesian lattice units and, for odd parity, change the coordinate of greatest rounding error h to its other neighbor. The new squared error is at most \(3h^2+1-2h\le1\) for \(0\le h\le1/2\). Odd integer sites attain 1. The Hessian estimate therefore allows \(\pi^2\sum_g (g^TMg)|p_g|/(2m^2)\) at extrema.

The code uses a different, valid estimate. Independently round each reduced coordinate randomly to adjacent grid endpoints with its mean unchanged. The linear Taylor term averages to zero. The expected squared phase displacement divided by \((2\pi)^2\) is at most \(\sum_i g_i^2/(4m^2)\) by independence. The second derivative of cosine has magnitude at most one, so the allowance is

\[
b=\frac{\pi^2}{2m^2}\sum_g |p_g|\sum_i g_i^2 .
\]

This proves the tensor interpolation formula in lines 16–19 and 148–159. No additional FCC factor belongs there. The grid product expands \(\cos(A+B+C)\) with all three two-sine terms negative. Inversion simultaneously negates the three indices, so retaining first-coordinate planes 0 through floor(m/2) and all other coordinates covers odd and even m. It does not require separate reflection symmetries. Aliasing at grid points is harmless for evaluation. The derivatives use the original frequencies.

For file stars, the FCC metric equals the squared norm of \((y+z-x,x+z-y,x+y-z)\). Signed permutations give the 48 operations in reduced coordinates, preserving every complete shell including inversion. The first-index lookup is valid on those shells. The reciprocal volume is \((2\pi)^3/\Omega\) with \(\Omega=a^3/4=101.306\). The smallest nonzero metric norm squared is 3, so \(g_{\min}^2=3\kappa_{\rm FCC}\). This lattice scale is independent of the gap parameter κ in (6).

### Exact products and norms

For distinct points let \(L_1=\sum|a_g|\) in integer units. The guard is evaluated with Python integers from `.tolist()`. Both powers have coefficients bounded by \(L_1^k\), hence at most \(2^{158}-1\) for k=2,3 on acceptance. The greatest permitted integer \(L_1\) is 7149018786131516. Even one int64 minimum fails before negation. With coordinate reaches R, the strides use dimensions \(6R_i+1\). A sum of k shifted coordinates lies in \([0,2kR_i]\), so it cannot spill into another coordinate. Subtracting the positive and negative packs is an exact signed integer identity. Adding \(2^{159}\) at every base-\(2^{160}\) digit puts every signed coefficient inside one digit. No borrow or carry survives. Decoding subtracts the bias. The selected sphere \(n\le k^2 n_{\max}\) and box \(|h_i|\le kR_i\) contain all sums by the triangle inequality. Lattice enumeration uses the valid coordinate bound \(h_i^2\le n(M^{-1})_{ii}\). The nonzero count is an additional check.

For both weight products and frame correlations `core.Convolver` uses dimensions \(s_i+t_i-1\), 96-bit slots and \(\sum a_i^2\sum b_i^2<2^{188}\). Cauchy–Schwarz gives magnitude below \(2^{94}\). Bias \(2^{95}\) leaves room even for the rounding addend \(2^{31}\). Dropping the low word and toggling the sign bit gives nearest rounding with half cases toward positive infinity. An int64 minimum in the signed pack, if reached, casts after negation to unsigned magnitude \(2^{63}\). The weight and residual products recover full coefficients as Python integers. There is no FFT wrap-around in these products. These arguments presume ordinary representable shapes and int64 indices as generated for feasible FCC boxes. Huge allocations are not guarded by a resource limit.

Let \(u=2^{-132}\), D be the integer difference array, and \(s=\text{sup_error}+u\sum|\text{coefficient rounding loss in integer units}|\). The union in `difference` retains density waves beyond the cube. The dictionary order agrees with the appended indices. Thus

\[
D_\infty=u\sum|D_g|+s,\quad
J^{1/2}=u\sqrt{\Omega\sum D_g^2}+s\sqrt\Omega,\quad
\tilde\rho\ge L^3-D_\infty,\quad \eta=D_\infty/L^3
\]

for lower and upper bounds L,H on p. Parseval gives the factor Ω, including for \(P_4=\int p^4\) from the square and \(P_6=\int p^6\) from the cube. There is no factor two for pairs of frequencies in a full sum.

The split rounds to at most \(2^{50}\) in magnitude and charges every removed or shifted bit to an additional uniform error l, including waves outside \(4n_{\max}\). Write r for the retained polynomial in physical units. The center of the odd product box is the constant mode. The subtraction of all other absolute coefficients gives \(pw\ge t>0\), hence \(1/p\le w/t\). Evenness gives \(W=\sum_g(wr)_g r_g=\operatorname{mean}(wr^2)\). By the triangle inequality,

\[
I=\left(\sqrt{\Omega W/t}+(s+l)\sqrt{\Omega/L}\right)^2\ge\int\tilde d^2/p .
\]

The three upper bounds for \(\int\tilde\rho\tilde d^2/p^4\) are \((1+\eta)I,(1+\eta)J/L,(H^3+D_\infty)J/L^4\). Also \(\int\tilde d^2/p^2\le I/L\). These match lines 351–370.

For \(S_0\), place one reciprocal cell at each omitted G. Its points are within the sum d of the edge lengths. For \(r=\sqrt{3000\kappa_{\rm FCC}}\), radial integration starting at \(r-d\), substituting \(t=|x|-d\), gives the tail \(4\pi\Omega(2\pi)^{-3}(1/t+d/t^2+d^2/(3t^3))\) evaluated at \(r-2d>0\). I counted 172382 nonzero included points, partial sum 4.72939233 and upper estimate 4.88215911 in floats.

### Lemma 2 and (6)

Put \(W=US^{-1/2}\), an isometry onto P. Right multiplication by \(W^*\) preserves the column Hilbert–Schmidt norm. The polynomial residual on W, after left projection, is \(QR_p S^{-1/2}\) for any Λ. This costs at most \((1-\epsilon)^{-1/2}\). On Q the two form bounds for K imply their convex combination, hence \(K\ge QDQ\) there. For each column r, maximizing \(2\Re\langle v,r\rangle-\langle v,Kv\rangle\) over the Q form domain gives \(\langle Qr,K^{-1}Qr\rangle\). Replacing the form by D and allowing all v increases the supremum to \(\langle r,D^{-1}r\rangle\). No commutation of D and Q is needed.

For the other summand \(\sqrt\kappa K^{-1/2}Q\) is a contraction. The mean squared norm of XP is \(\int\rho X^2/2\) by spin normalization. Minkowski in k and the columns gives precisely

\[
\omega\le\sqrt{\frac{\kappa}{1-\epsilon}\mathop{\mathrm{avg}}_k\operatorname{Tr} R_p^*D^{-1}R_p}
          +\sqrt{\tfrac12\int\rho X^2}.
\]

Here and below \(\mathop{\mathrm{avg}}_k\) denotes the normalized zone average. The degree count for the polynomial rows works on boxes and for the supplied maps, whose k coordinates are separately affine in each cube variable. Use degrees after substitution and add Jacobian degree to the squared integrand. Nothing in `cuberoot.py` certifies the first summand or its omitted rows.

### Independent energy calculation

Set \(F=S-I\), \(q=\mathop{\mathrm{avg}}_k\operatorname{Tr} F^2\), \(f=\rho-\tilde\rho\). The projector difference is \(W F^2 W^*\), so \(0\le f\le\epsilon^2\rho\), \(\int f=2q\), \(q\le N\epsilon^2\). For \(y=\rho^{1/3}\), the exchange remainder has the exact factorization

\[
A=y^4+\tfrac13p^4-\tfrac43py^3
  =\tfrac13(y-p)^2(3y^2+2py+p^2).
\]

Multiplying the last parenthesis by \(p^2\) gives at most \((y^2+yp+p^2)^2\), with difference \(y^4+2py^3\). Thus \(0\le A\le d^2/(3p^2)\), including y=0. Also \(|y-p|\le|d|/p^2\). Since \(d=\tilde d-f\), the stated absolute majorant follows.

The Hartree contribution inside \(2\mathop{\mathrm{avg}}_k\operatorname{Tr}H_pP\) is \(D(\tilde\rho,\rho)\). Subtracting it from the exact half self-energy leaves \(-D(\tilde\rho,\tilde\rho)/2+D(f,f)/2\). The exchange contribution inside that trace is \(-(4c/3)\int p\rho\). The remaining exchange is \((c/3)\int p^4-c\int A\). Using \(\operatorname{Tr}P=N\) before approximating the shifted trace gives the exact identity

\[
E(P)-B=2\mathop{\mathrm{avg}}_k\operatorname{Tr}\big[F^2 S^{-1}M_\nu\big]+\tfrac12 D(f,f)-c\int A .
\]

\(F^2 S^{-1}\) is positive with trace at most \(\operatorname{Tr}F^2/(1-\epsilon)\). Diagonalize this factor and bound the diagonal entries of \(M_\nu\) in that basis by \(\bar m\). This works for indefinite, noncommuting \(M_\nu\). The frame term is therefore between \(\pm 2\bar m q/(1-\epsilon)\). The zero Fourier mode of f need not vanish. The Hartree multiplier is zero there and at most \(4\pi/g_{\min}^2\) elsewhere. Consequently

\[
0\le\tfrac12D(f,f)\le\tfrac12(4\pi/g_{\min}^2)\epsilon^4\int\rho^2
\le (4\pi/g_{\min}^2) N R^3\epsilon^4 .
\]

The lower endpoint subtracts the frame allowance and \(c\int (|\tilde d|+\epsilon^2\rho)^2/(3p^2)\). The upper endpoint adds the frame and Hartree allowances. This proves (7). In particular replacing \(2\nu N\) by an approximate charge without accounting for its error would change the identity. The displayed B keeps the exact charge. If another density s is used consistently in the Hartree potential and subtraction, the new remainder is \(D(\rho-s,\rho-s)/2\) and needs its own bound.

### All three lists

Write \(e=\epsilon^2\), \(U_b=(1+\eta)/(1-e)\), \(T=(H^3+D_\infty)/(1-e)\), \(C_H=4\pi/g_{\min}^2\), \(A_w=(1+\eta)I\), \(P_5^+=\sqrt{P_4P_6}\). These give \(\rho\le U_b p^3\), \(R^3\le T\) and \(\int p^5\le P_5^+\). My upper bounds in Hartree agree with `Bounds.lists` term for term.

1. The contribution to (6) is at most
   \[
   \tfrac43c\left[\sqrt{A_w/(2(1-e))}+e\sqrt{U_b^3 P_5^+/2}\right]
       +C_H\sqrt N\,T e .
   \]
   The first term changes the weight from \(\tilde\rho\) to ρ. In the second, \(\rho^3/p^4\le U_b^3p^5\). The Hartree estimate uses \(\sqrt{T/2}\|V_H[f]\|_2\le\sqrt{T/2} C_H e\sqrt{2NT}\).
2. The operator allowance is
   \[
   \tfrac{20}{9}c(D_\infty+eT)/L^2+4\pi\sqrt{S_0/\Omega}\,e\sqrt{2NT}.
   \]
   J has exchange coefficient \(4/3+8/9=20/9\), also sufficient for H. Fourier Cauchy–Schwarz uses \(\sum|f_G|^2=\|f\|_2^2/\Omega\).
3. The exchange-only energy allowance is
   \[
   c\left[(\sqrt{I/L}+e U_b\sqrt{P_4})^2/3+(8/3)HN e\right].
   \]
   The square comes from Minkowski for \((|\tilde d|+e\rho)/p\). The last term bounds \((4/3)c\int pf\le(8/3)cHq\) when the tangent uses the approximate density. **For (7) use just the squared term times c/3.** The full list is conservative as an allowance for that remainder, but counts linear exchange twice if combined unmodified with the frame allowance. It is not a bound for total energy error on its own.

At zero epsilon each first column agrees with its full expression. For positive epsilon the first column alone does not cover the change of density. One Ha is two Ry, so squaring a contribution in Ha gives the factor four in Ry². A share of the norm budget is \(s\sqrt{\mathrm{BUDGET}}/2\) in Ha. Contributions must be added as norms before squaring. The printed r² entries concern one contribution, not the total residual.

### Frame mode and pointwise error

Use a column matrix V for the fixed waves scaled by \(2^{-34}\), and let C be the wedge-weighted mean of the frame coefficients sandwiching \(2I-S\). The density matrix before group averaging and spin is \(VCV^*\). In cubic coordinates the FCC chamber is \(0\le z\le y\le x\le1,\ x+y+z\le3/2\), from the axis and body-diagonal reciprocal neighbors. Other even triples give redundant inequalities by \(|n_i|\le n_i^2/2\) for even components. For odd triples start at absolute components 1 and use \(|n_i|-1\le(n_i^2-1)/2\). The outer faces are triangle XUW and quadrilateral LKWU split along LW. Joining to the origin gives exactly the three wedges. Rotations and inversion cover the zone up to boundaries.

The cube map has normalized Jacobian \(6u^2v\) against cube mean. Each axis of degree d in the frame needs at most \(4d+2\) for C with Jacobian. The Gauss order \(3d+4\) in `check.integrals` more than suffices. Lines 182–187 accumulate the correct outer products with both band indices. The Chebyshev transform for the defect uses sufficient degree and a sum of coefficient Frobenius norms. Wedge weights include the group order once. Averaging frequencies over the 48 operations afterwards applies the required symmetry extension. Without extending U on the other wedges by this group, the same assertion about an arbitrary full-zone U would not follow.

Each Fourier coefficient of Ω times a density is twice a trace against a partial shift of norm at most one. Consequently the nuclear norm bounds every coefficient simultaneously. With Z the proposed square root, B the rounded orbital matrix in physical units and \(E=VZ-B\), the coefficient error is at most

\[
2\|V\|^2\sqrt r\|C-ZZ^*\|_F+
2(2\|B\|_F\|E\|_F+\|E\|_F^2).
\]

Indeed \(\|V\|^2\le1+\|V^*V-I\|_F\), and the second difference is \(BE^*+EB^*+EE^*\). Discarded eigenvalues, including any negative ones, stay in the measured defect. At bits=46 the actual correlation scale is \(2^{-60}\), despite the stale “2^-56” comment at line 87. Each rounded column adds at most \(2\cdot2^{-61}\) with spin. Reversal on all three axes forms differences of frequencies. Every true and rounded difference has metric norm squared at most \(4n_{\max}\) and coordinates within twice the box reach before rotations. Points missed by `hit` have exact zero there. Group operations preserve the sphere and can move values into those positions in the final average. No wave beyond the sphere is needed.

Each column's absolute rounded coefficient is at most its `most` by Cauchy–Schwarz. The sum guard below \(2^{62}\) protects all partial int64 sums. Conversion to object **before** adding group terms avoids wrap. The unit includes spin, group order and Ω. Averaging cannot enlarge a uniform coefficient allowance η. Summing absolute values gives \(\#g_d\,\eta/\Omega\) at every x, including the mean mode. The upper endpoint, scaling by \(2^{100}\), ceiling and extra unit at lines 122–123 are safe if conversion succeeds. No claim about the actual archive follows from this source review.

### Rounding and refusal boundaries

* The internal range calculation uses rational arguments to ball sine and cosine, finite checks, minima of lower endpoints and maxima of upper endpoints. The strict positivity tests, the tests on t and the mean, and the budget comparisons do not rely on the diagnostic floats. This uses standard Arb enclosure and definite-comparison semantics. An overlap cannot certify a strict inequality. Nonfinite bounds fail `upper` or the relevant checks. NaNs or exceptions can also prevent completion.
* The FFT, cube root, clipping and reciprocal fit are guesses. The resulting integer arrays determine the certificate. In frame mode the eigensolver and floating orbital product are guesses too. Finite Z is rounded to a multiple of \(2^{-62}\) of magnitude below 2. Scaling it back by \(2^{62}\) is exact for these binary64 values. The integer residual uses shift \(62+34-46=50\). The four split matrix products have fewer than 1024 summands, each at most \(2^{50}\) in magnitude. Recombination and squaring use Python integers. The measured orbital error therefore includes the entire floating product error.
* For `core.gram` each limb is at most \(2^{20}\) and any partial dot product of at most 8192 terms has magnitude at most \(2^{53}\), exactly representable in binary64. The sum over at most 256 chunks is at most \(2^{61}\) in int64. This relies on ordinary binary64 dot products, as stated in core, and no reduced precision or transformed matrix algorithm. The randomized check alone is insufficient. For the frame's fixed columns the tested sizes also keep the products with n and g in range.
* With valid data a negative density somewhere or an error radius reaching the declared minimum cannot pass \(L^3-D_\infty>0\). A dip of p to zero cannot pass the range test. For example \(1/2+\cos(2\pi m x_1)\) equals 1.5 at every grid point but has bend \(\pi^2/2\), forcing refusal. A large positive error can cause conservative refusal even for a positive density. A failed weight or residual budget also stops the proof.
* Epsilon zero is allowed. For \(|\epsilon|\ge1\) the lists refuse, possibly after earlier output. Negative values of smaller magnitude pass by squaring but cannot serve as upper bounds on a norm. Very near 1 the denominators grow, and an unresolved comparison with 1 refuses. A frame with those parameters is only an assumption. Nonfinite fractions or star integers generally raise conversion errors. Nonfinite Q fails the integer cutoff conversion. Huge values can fail conversion, grid allocation, the slot tests or the budget. Some failures are tracebacks or resource exhaustion, not clean refusals. I found no valid path from a huge coefficient through an overflowing slot to a successful proof. Negative Q is silently squared. The finite checks in the proof do not make the separate float comparison column rigorous.

## Independent tests and limits

**Integer and fraction checks.** I compared full signed base-\(2^{160}\) square and cube digits with direct dictionary convolution on a negative one-term input at the permitted threshold and 180 signed examples on \(\{-1,0,1\}^3\) (seed 981). For the latter I filled the remaining size budget with a negative constant. All digits and the entire recomposed integers agreed. Increasing the threshold by one fails the mathematical guard. This exercises the encoding identity independently of NumPy byte conversion.

For a small synthetic frame I used the origin and the eight signed cubic diagonals, two columns, one constant band with coefficient vector (1,1/8), and a first column with nonconstant integers (37,21,−23,41,24,19,−17,13) in units \(2^{-34}\) and constant coefficient 1. The second was the first diagonal unit vector in lexicographic order. I formed the exact matrix and rounded correlations with fractions, then averaged all signed permutations. There were 35 difference sites in a sphere of 59. With norms evaluated in floats the largest unaveraged coefficient error used 35.57% of η, the averaged one 3.43%, and the absolute sum used 0.685% of the pointwise allowance \(2.29\,10^{-14}\).

**Sampled in binary64.** For \(p=1+\cos(2\pi x_1)/4\), \(\tilde d=2^{-21}(1-\cos(2\pi x_1))^2\), and m=31, the actual minimum is 0.75 halfway between two planes. The lower bound was 0.74999890167. The grid loss consumed **99.9144%** of bend. The maximum was 1.25 versus 1.25128377. The density minimum was 0.42187309 versus 0.42187124. The maximum discrepancy attained the coefficient sum \(2^{-19}\). The exact squared integral was \(354571/3518437208883200\). With the 128-point reciprocal fit, t was 0.96303886. On 131072 independent points the weighted integral was \(1.26624\,10^{-10}\) versus \(1.30039\,10^{-10}\), or 97.37%. The integral with weight \(1/p^2\) used 92.19%. Actual root residual, operator difference and exchange remainder used 32.89%, 33.33% and 61.46% of their zero-epsilon bounds.

For the supplied JSON I independently enumerated 9841 FCC waves and 298 stars by sorted absolute Cartesian coordinates. I used a standard-library radix-two transform on \(128^3\) points, Q=24, 23505 p waves, and rounded p and w to the stated bit counts. The largest coordinate of p was 19, so the cube fits without folding on this grid. I reconstructed the spectral discrepancy and split in floats, **without** certifying transform error or emulating the final low-bit split rounding. The following are estimates of the method, not a run of the certificate.

| Quantity | Sample or independent evaluation | Reconstructed bound |
|---|---:|---:|
| minimum p | 0.06718437 | ≥ 0.06362279 |
| maximum p | 1.20071820 | ≤ 1.20427979 |
| minimum declared density | 0.0003032512 | ≥ 0.0002469493 |
| maximum absolute discrepancy | 4.08386e−6 | ≤ 1.05868e−5 |
| squared integral | 1.38144e−12 | same by exact grid quadrature for this support |
| minimum pw | 0.99975749 | ≥ 0.99927337 |
| weighted integral | 2.02692e−12 | ≤ 2.11201e−12 |
| integral with weight 1/p² | 3.80676e−12 | ≤ 3.18850e−11 |
| actual exchange residual in Ha | 3.30450e−7 | ≤ 1.01194e−6 |
| actual exchange operator difference for J in Ha | 2.66314e−6 | ≤ 0.00429250 |
| exchange tangent remainder in Ha | 6.24782e−13 | ≤ 7.84965e−12 |

The squared discrepancy has coordinate degrees at most 114, so the 128-point rule in each coordinate integrates it exactly in exact arithmetic. The sampled p minimum was at (1/2,1/2,1/2). Direct cosine sums on 12 successive halved 3×3×3 neighborhoods starting at half a grid interval did not lower it. The weighted estimate used 95.97% of its bound. The two simpler bounds were 2.26055e−11 and 1.47253e−7. The squared residual allowance was 4.09612e−12 Ry². The supplied charge is exactly \(288230376151711578811/144115188075855872000\), about \(1.15\,10^{-15}\) below 2. In particular it cannot literally be the exact N=1 zero-defect density. The declared-polynomial checks remain meaningful.

**Energy and residual stress tests in floats.** With seed 702 I used 5000 rank-two examples on three consecutive Fourier modes. I orthonormalized two random real columns, scaled them by \(\sqrt{1+f_i}\) with independent defects in [−0.98,0.98], and used random symmetric one-body compressions including off-diagonal entries, random shifts and positive constant-plus-cosine p. I evaluated E and B separately using Fourier Hartree multipliers and 128-point integration for exchange. The identity above agreed within \(1.54\,10^{-15}(1+|E-B|)\). Worst ratios of signed error to the corresponding lower and upper allowances were **0.99876 and 0.71090**. The trace term reached 0.99669 of its own bound. These test the algebra independently of a spectral gap. For a uniform one-band density \(2/\Omega\) with \(p^3=(1-\epsilon^2)\rho\), the exchange-only list gave 5.32294562e−7 Ha versus actual 5.32294518e−7 at epsilon 0.001, and 1.88210 versus 0.39707 at 0.99. The same constant examples used 23.29% and 5.29% of the respective full residual allowances and 14.91% and 5.01% of the operator allowances. Here the Hartree potential of a constant vanishes. These are tests of the list formulas with ideal constant p, independent of coefficient quantization.

In 200000 real two-dimensional tests for (6) I varied rank-one P, positive diagonal D, \(K=QDQ|_Q\), \(\kappa/K\in[0.5,1]\), a scalar frame defect, the residual column and a real diagonal X. The largest ratio was 0.99776. Equality is possible in the abstract norm step with X zero, \(S=1-\epsilon\), constant D=K and a residual in Q.

**Limits of the evidence.** The large transform took about a minute and peaked near 0.6 GiB. All tests stayed below the requested limits. The exact inequalities above are mathematical and source-level checks. The floating tests provide evidence about size and tightness only. I assume the specified Arb, NumPy and integer library semantics. I could not test those implementations, the missing archive, the SCF provenance, or the exact output for the supplied density. The copies also use sibling import paths from their original layout. I did not change them. I did not check the other theorems, prove a crystal gap or establish the frame hypotheses for the supplied declared density.
