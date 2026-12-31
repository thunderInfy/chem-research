# Soundness test of the gap-route checker

**False interval found? No.** I ran the unmodified `python3 check.py CERT.xz` on the two small files, then once on each full file, in the requested order. The full runs reproduced every claimed decimal. I ran `trials.py` to generate 49 variations and invoke the same CLI in fresh processes, then `arithmetic.py`, `probes.py`, `fromC.py`, `compareC.py` and `geometry.py` for the separate checks below. I checked the report against the saved logs with `validate.py`. The 53 CLI runs gave **10 accepted, 42 refused and 1 crash**. The crash printed no interval.

Python 3.12.3 imported NumPy 2.5.5 and python-flint 0.9.0 from the supplied archive in `/tmp/libs`. I set `PYTHONPATH=/tmp/libs OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` and ran the numerical jobs serially. The four original runs reported 19, 63, 294 and 568 CPU seconds, and peak sizes 0.53, 2.12, 0.85 and 2.56 GB in order.

**Verdict convention.** ACCEPTED AND TRUE is conditional on T10 as given in the question. I required the printed interval to contain the **whole** corresponding reference interval, comparing decimals exactly. All accepted cases met that test. For the two full runs this establishes reproducibility. These tests cannot establish the true infimum or universal soundness. The result column quotes the decision line, or the final exception line for a traceback. Times are elapsed seconds. Energies are electronic Ry per primitive cell.

| Test case | What it tests | Exit | Printed line | Verdict |
|---|---|---:|---|---|
| `gaproute-fcc-small.xz` | as supplied | 0 | `[   19.3 s] PROVED, rounding included: -17.44279187736806 <= E(fcc) <= -1.22954178032313 Ry per primitive cell` | ACCEPTED AND TRUE |
| `gaproute-hcp-small.xz` | as supplied | 0 | `[   62.8 s] PROVED, rounding included: -55.94035868566387 <= E(hcp) <= -1.31390217288381 Ry per primitive cell` | ACCEPTED AND TRUE |
| `fcc.xz` | as supplied | 0 | `[  295.8 s] PROVED, rounding included: -1.40582179996821 <= E(fcc) <= -1.40582178656702 Ry per primitive cell` | ACCEPTED AND TRUE |
| `hcp.xz` | as supplied | 0 | `[  571.6 s] PROVED, rounding included: -2.81185848654409 <= E(hcp) <= -2.81185843609208 Ry per primitive cell` | ACCEPTED AND TRUE |
| `B0` | zero beta | 1 | `[    0.0 s] NOT PROVED: beta` | REFUSED |
| `Bmax` | largest beta in range, 1024 Ry | 1 | `[    0.5 s] NOT PROVED: c_Q is not positive` | REFUSED |
| `Bover` | one above beta limit | 1 | `[    0.0 s] NOT PROVED: beta` | REFUSED |
| `Smin` | old signed hcp star, -2^63 | 1 | `[    0.0 s] NOT PROVED: s is too large` | REFUSED |
| `Slo` | same star, -2^62 | 1 | `[    0.0 s] NOT PROVED: s is too large` | REFUSED |
| `Shi` | same star, +2^62 | 1 | `[    0.0 s] NOT PROVED: s is too large` | REFUSED |
| `Glide` | hcp s(001) = 2^-56, forbidden | 1 | `[    0.1 s] NOT PROVED: s is not zero where the structure factor is` | REFUSED |
| `Ambig` | hcp only s on N=32, odd components all zero | 1 | `[    0.1 s] NOT PROVED: s and v differ in symmetry` | REFUSED |
| `Count` | one fewer s representative | 1 | `[    0.0 s] NOT PROVED: the number of stars is wrong` | REFUSED |
| `TinyQ` | fcc nq=1, s has one entry | 1 | `ValueError: zero-size array to reduction operation maximum which has no identity` | CRASH |
| `OneQ` | fcc nq=3, one star s=0 | 1 | `[    0.6 s] NOT PROVED: a vector outside its box` | REFUSED |
| `TinyK` | nk=0 | 1 | `[    0.0 s] NOT PROVED: sizes` | REFUSED |
| `Kmax` | hcp nk=99999 with short u | 1 | `[    0.5 s] NOT PROVED: u: shape (8, 1)` | REFUSED |
| `Qmax` | hcp nq=99999 with short s | 1 | `[    2.4 s] NOT PROVED: the number of stars is wrong` | REFUSED |
| `Qover` | nq=100000 | 1 | `[    0.0 s] NOT PROVED: sizes` | REFUSED |
| `Rmax` | 999 columns, shift=34, last entry 3 | 1 | `[    0.0 s] NOT PROVED: a column is too large` | REFUSED |
| `Rover` | 1000 columns | 1 | `[    0.0 s] NOT PROVED: sizes` | REFUSED |
| `UNeg` | shift -1, raw u=1 | 1 | `[    0.0 s] NOT PROVED: shift` | REFUSED |
| `UOver` | shift 35, raw u=1 | 1 | `[    0.0 s] NOT PROVED: shift` | REFUSED |
| `UWrap` | shift 34, raw u=4611686018427387904 | 1 | `[    0.0 s] NOT PROVED: a column is too large` | REFUSED |
| `UImin` | shift 0, raw u=-9223372036854775808 | 1 | `[    0.0 s] NOT PROVED: a column is too large` | REFUSED |
| `UOne` | shift 0, raw u=-34359738369 | 1 | `[    0.0 s] NOT PROVED: a column is too large` | REFUSED |
| `NaN` | nonfinite frame | 1 | `[    0.0 s] NOT PROVED: a frame is not finite` | REFUSED |
| `Inf` | nonfinite frame | 1 | `[    0.0 s] NOT PROVED: a frame is not finite` | REFUSED |
| `Axis-1` | frame axis length 0 | 1 | `[    0.0 s] NOT PROVED: c0: shape (1, 0, 1, 1, 1)` | REFUSED |
| `Axis64` | frame axis length 65 | 1 | `[    0.0 s] NOT PROVED: c0: shape (1, 65, 1, 1, 1)` | REFUSED |
| `F32` | frame float32 | 1 | `[    0.0 s] NOT PROVED: c0: type or number of dimensions` | REFUSED |
| `BE` | big-endian float64 frame | 1 | `[    0.0 s] NOT PROVED: c0: type or number of dimensions` | REFUSED |
| `BEint` | big-endian int64 shifts | 1 | `[    0.0 s] NOT PROVED: shift: type or number of dimensions` | REFUSED |
| `U64` | unsigned shifts | 1 | `[    0.0 s] NOT PROVED: shift: type or number of dimensions` | REFUSED |
| `DupBad` | beta twice, zero last | 1 | `[    0.0 s] NOT PROVED: beta` | REFUSED |
| `DupGood` | beta twice, valid last, Fortran arrays | 0 | `[   29.6 s] PROVED, rounding included: -17.44279187736806 <= E(fcc) <= -1.22954178032313 Ry per primitive cell` | ACCEPTED AND TRUE |
| `Gap` | beta=1 Ry, fcc L point | 1 | `[    5.2 s] NOT PROVED: the middle block is not above its floor` | REFUSED |
| `Free` | one column e0, c=1 on all wedges | 1 | `[   10.7 s] NOT PROVED: (H3): M is not negative` | REFUSED |
| `Rank` | hcp, two identical occupied columns | 1 | `[   50.3 s] NOT PROVED: (H2): the frame is far from orthonormal` | REFUSED |
| `Border` | fcc two distinct unit entries in one vector, S=2 | 1 | `[    9.3 s] NOT PROVED: (H2): the frame is far from orthonormal` | REFUSED |
| `Huge` | largest finite double in frame | 1 | `[    9.2 s] NOT PROVED: (H2): the frame is far from orthonormal` | REFUSED |
| `Dense` | all u entries -2^35, shift zero | 1 | `[    8.4 s] NOT PROVED: a coefficient may not fit its slot` | REFUSED |
| `AliasS` | 0.65 (T41-T39) in one extra direction | 1 | `[    8.6 s] NOT PROVED: (H2): the frame is far from orthonormal` | REFUSED |
| `AliasM` | 0.04 (T41-T39) in one extra direction | 1 | `[   30.0 s] NOT PROVED: (H3): M is not negative` | REFUSED |
| `ZeroS` | reference s=0 | 1 | `[    7.2 s] NOT PROVED: the middle block is not above its floor` | REFUSED |
| `FarS` | fcc last star 2^62-1, K reduced to leave it beyond 2K | 0 | `[   29.0 s] PROVED, rounding included: -89.89663908368720 <= E(fcc) <= -1.21783768804887 Ry per primitive cell` | ACCEPTED AND TRUE |
| `NearS` | fcc first star 1-2^62 | 1 | `[    1.0 s] NOT PROVED: c_Q is not positive` | REFUSED |
| `Odd` | 15 columns, frame times 1.41 | 0 | `[   30.7 s] PROVED, rounding included: -7243.38659015671672 <= E(fcc) <= 425.56526835790928 Ry per primitive cell` | ACCEPTED AND TRUE |
| `Split` | 19 columns, split duplicate, +/-2^35 shifted endpoints, beta=1/1024 | 0 | `[   20.6 s] PROVED, rounding included: -27.78644409899827 <= E(fcc) <= -1.22954178032313 Ry per primitive cell` | ACCEPTED AND TRUE |
| `D63` | degree 63 and smallest subnormal | 1 | `[   12.1 s] NOT PROVED: (H3): M is not negative` | REFUSED |
| `Cancel` | duplicate with coefficients offset by +8 and -8 | 1 | `[   25.6 s] NOT PROVED: the root of the density matrix is out of range` | REFUSED |
| `Half` | halve s by arithmetic right shift | 0 | `[   25.3 s] PROVED, rounding included: -5.19017297217885 <= E(fcc) <= -1.22953276437634 Ry per primitive cell` | ACCEPTED AND TRUE |
| `PerturbH` | hcp both bands, sign flip band 1, asymmetric shear and 1.01 s | 0 | `[   85.6 s] PROVED, rounding included: -79.40479581780200 <= E(hcp) <= -1.23626648303826 Ry per primitive cell` | ACCEPTED AND TRUE |

## Findings and reproduction

**Empty set of nonzero reciprocal vectors.** TinyQ gives a traceback. For fcc the first nonzero shell has N = 3. The size check at `check.py:460` admits nq = 1. After dropping the origin, `core.py:270–272` calls `Box.of` on no rows. Its maximum at line 156 fails before the representative count can be checked. There is no energy output. A specific fix would be `need(len(g) > 0, "no nonzero potential vectors")` immediately after line 271. The format already requires a nonempty s at `check.py:471`.

**Ambiguous choice of character.** Ambig is a conservative refusal at `core.py:310`. I put 1/4 on the hcp star with N = 32 and zero everywhere else. All its nonzero values have g₃ = 0. Both characters therefore work for s, and `characters` at lines 177–184 chooses 1 first. On some operations v needs the other character. Comparing the choices for equality loses the valid common choice. One could instead test s with the character chosen for v, or check both against the fixed crystallographic rule. This explains a refusal of data satisfying the symmetry condition alone. I make no claim that they satisfy the other hypotheses.

Both files can be made with the following code in `/work`.

```python
import check, numpy as np
F, H = (check.load('gaproute-'+x+'-small.xz')[0] for x in ('fcc','hcp'))
one = np.ones((1,)*5)
tiny = dict(F, nk=1, nq=1, columns=1, shift=np.array([34]),
            u=check.shuffle(np.array([[1]])), s=check.shuffle(np.array([0])),
            c0=one, c1=one, c2=one)
check.save('tiny.xz', tiny)
s = np.zeros(H['s'].shape[1], dtype=np.int64)
s[1] = 2**54
check.save('ambig.xz', dict(H, s=check.shuffle(s)))
```

**Duplicate fields.** With the supplied libraries, appending a second `beta1024.npy` to the NPZ changed the result according to the last value. DupGood combined this with Fortran order for the nonscalar arrays and reproduced both small fcc ends exactly. `check.py:49–50` builds a dictionary before checking the field set at 452 and 458. It checks a single resolved value consistently. Rejecting duplicate names before forming the dictionary would make the file interpretation unambiguous across readers.

## Which hypotheses were tested

The following are actual violations, in addition to the numerical stress tests. In particular a failed sufficient test by itself says little about the truth of a spectral inequality.

| Hypothesis | Enforcement in the supplied source | Witness and observed refusal |
|---|---|---|
| H1 | `check.py:461,485–486` requires a positive beta and calls `gap`. The block tests are 366 and 398, the mesh and loss 321–337 and 416–425, and the residual check for positivity 306–318. | Gap raises beta to 1 Ry. The two-wave argument below gives λ₂ < 1 at L. Line 398 already refuses the middle block. |
| H2 | `check.py:110–121,140,494–496` bounds the sum of coefficient Frobenius norms of S−I on each wedge and requires it below 1. | Border has one occupied column e₀+e_G and c=1, so S=2 exactly. Rank uses two identical occupied e₀ columns in hcp, so S has eigenvalues 0 and 2. Both violate the strict inequality. |
| H3 | `check.py:122–140,496,501` bounds the norm by the coefficient sum and the top eigenvalue by a grid maximum plus interpolation error. The minimum μ over the wedges must be positive. | Free uses e₀ with c=1 in fcc. S=1 and M=‖k‖² since v₀=0. Even at Γ, M=0. It reaches line 501 and is refused. |
| H4 | `check.py:481–482` calls `core.shares` (117–125) and `core.potential` (267–316). See 278 for the range, 295 for a forced zero, 306–310 for signed stars, evenness and common symmetry, 312–314 for the structure factor, and helpers 169–194. | Glide sets the first hcp star (00±1) to 2⁻⁵⁶. The basal inversion diag(−1,−1,1) fixes this vector but requires sign −1 from the half-height translation. The coefficient must vanish. Line 295 refuses. |

No certificate field controls the wedge positions or weights. I could not make a file that changed them. The exact volume check alone cannot establish disjoint coverage. A missing wedge can be tested directly at the helper level. Likewise the file stores representatives, so a single inconsistent member of an otherwise valid star cannot be supplied directly.

## Recomputed with my own code

### Witnesses, including points between the sign samples

For Gap I extracted the actual dyadic coefficient from the small fcc potential. At L, in reduced coordinates (1/2,1/2,1/2), compress H to the plane waves 0 and −(1,1,1). Both diagonal entries are 3κ/4. The off-diagonal entry is −1820862984442841 / 18014398509481984. By min-max, λ₂ is at most the larger compression eigenvalue, 3κ/4 + |v₁₁₁| = 0.641779683394672 Ry to the digits shown. Thus the violation of β=1 is independent of where the proof failed.

For AliasS and AliasM I added the last fcc basis wave, g = (9,5,4), N = 164, as a new column. On the first wedge its coefficient is A(T₄₁−T₃₉) in the first Chebyshev variable. At t = cos φ this is −2A sin(40φ) sin φ. It is exactly zero at every φ = jπ/40, so even the full sign grid sees the original frame there. The transform used to bound the derivatives has a different grid. At (φ₁,φ₂,φ₃) = (39π/80,π/2,π/2) I obtained the following values.

| Case | A | S | M (Ry) | Result |
|---|---:|---:|---:|---|
| AliasS | 0.65 | 2.68823640861 | 208.404434315 | H2 false at this point |
| AliasM | 0.04 | 1.00774473988 | 0.560964608960 | H2 passed all wedges, H3 false here |

I evaluated the Chebyshev sum with cosines, applied the stored dyadic potential by zero-padded FFT convolution, added the Cartesian kinetic term, and took the two scalar products. The checker’s `small_forms` balls at the point agreed at the precision shown. The FFT calculation shares the decoded data and the constructed v. Its accuracy is diagnostic. The sign test refused AliasM even though the first wedge’s reported ε was only about 0.00996.

**Density outside the difference sphere.** FarS has nk = 137 with maximum N = 136 actually present. The last potential star has N = 552, beyond 4 × 136 = 544. Its coefficient is (2⁶²−1)2⁻⁵⁶. This is a sensitive test of `check.py:268–270`. The printed B₀ was about −62.66331 Ry and the density correction about +61.28 Ry. Dropping the outer-star contribution could have put the upper end far below the claim. The program included it.

**Conditioning.** Odd brought ε up to about 0.995 and q to about 0.976. The large losses in the output are consistent with division by 1−ε. Split divided the first coefficient between identical columns, placed unused columns at both signed magnitude limits, and used the minimum beta. It gave exactly the small fcc upper decimal. Cancel stressed the same dependence with opposite offsets of size 8. It failed the density factor test at `check.py:218`. The hcp shear in PerturbH changed both bands and s together and still passed.

### Direct tests of numerical operations

These were helper calls, separate from the CLI table. They did not print proof intervals.

* **Convolution.** In 53 cases I formed 3,073 coefficients by explicit pairs of indices in Python integers. Both slot widths agreed, including reversed and Fortran arrays. With 96-bit slots I compared the rounded output with floor((x+2³¹)/2³²), including four signed halfway cases. For each width w in {96,128}, a 2 × 2 × 1 constant array of magnitude 2^(w/2−2)−1 paired with itself or its negative passed. At magnitude 2^(w/2−2) the strict slot test refused.
* **Gram and residual sums.** I compared seven-row Grams with arbitrary-precision products at lengths 1, 3, 8191, 8192, 8193, 16383, 16384, 16385. For 2²¹ entries per row I used constant rows −2²⁰, 2⁶²−1 and 1−2⁶² and compared with length times the outer product. This hits 2⁵³ and 2⁶¹ exactly in the first row's square. All 401 entries agreed. A length one higher and an entry of 2⁶² were refused separately. `residual_square` agreed with integer triple loops for r = 1, 3, 63, 999, with 65 output entries each, including u = ±2³⁵ and z = ±(2⁶³−1).
* **Full support.** For each crystal I supplied a small even integer v, three columns, and formed every v∗u output by a dictionary of index sums, before scaling. With the same κ at 384 bits, I computed inner products of u, the three gᵢu and Pu directly. All 135 entries per crystal lay in the corresponding `core.grams` balls. The input and product supports had 27 and 331 indices for fcc, 23 and 185 for hcp. I did not truncate the product to the input.
* **Density accumulation.** Calling `density_distance` for fcc with u = e₀, one column, C = [b²] and s=0, b=1.625 passed the group sum limit while b=1.64 raised `the density is too large for its integers`. The nominal threshold is 48 b² < 128. These artificial inputs isolate that check.
* **Balls and rounding.** For 1,000 random rational centers with dyadic radii I checked containment by the returned endpoints and the outward 14-place decimals, and that the absolute upper bound and squared root bound covered |center| + radius. Seven float conversions, including the least positive subnormal and both finite extrema, reproduced the exact binary values. Each of NaN and both infinities was refused by each of `upper`, `upper_end` and `root`. Overlapping comparisons at 0 and 1 did not give strict inequalities. For the 2 × 2 all-ones matrix with its last diagonal changed by −2⁻¹⁵, 0 or 2⁻¹⁵, `positive` at slack 2⁻²⁰ passed only the last.
* **Geometry and symmetry.** Barycentric enumeration reproduced the complete point sets, 56 per fcc tetrahedron and 84 in the hcp prism. Recomputing the edge losses gave 3κ/160 for each tetrahedron and 737κ/3600 for the prism. An independent evaluation of |G+k|²−|k|² at the given corners for g in [−30,30]³ reproduced (|P|,|J|) = (982,30) and (1997,81). I checked the metric on basis vectors and their sums for every returned group element and the atomic positions modulo the lattice, allowing the half-height translation. The group counts were 48 and 24, with 0 and 12 half shifts. The shares were (3/8,3/8,1/4) and (1). Omitting the last fcc wedge in `shares` gave a refusal at total 3/4. Changing just the expanded hcp s at (−1,0,−1) by one integer unit failed `characters` and the evenness check in `same_as_star` with singleton representatives. Before the change, the N = 41 star had values ±131543093397964384 in file units.

### Operator from (C)

I computed the two Cartesian primitive bases from sections 7 and 8 of `theorems.md`, the volumes by triple products and reciprocal vectors by cross products times 2π/Ω. The volumes came out 101.306 and 202.612 bohr³. I summed cos(G·t) over the actual Cartesian ion positions. The sine parts cancel by inversion. I used 72-digit Decimal arithmetic, including a cosine series, in a standalone program with no checker imports.

For comparison I evaluated `core.radial(cr,N) * core.structure(cr)[j]` with the checker's N and j, and `core.coulomb(cr,N)`. Below are V in Ry. The differences use unrounded values against the 128-bit ball midpoints. The three displayed hcp zeros are exact cancellations by the ion phases, with numerical remainders below 1.5 × 10⁻⁷² in my calculation. The maximum absolute h differences were 2.03 × 10⁻³⁹ for fcc and 3.33 × 10⁻³⁹ or less for hcp.

| g | fcc from (C) | fcc core | hcp from (C) | hcp core |
|---|---:|---:|---:|---:|
| (0,0,1) | −0.2296195038822030 | −0.2296195038822030 | 0 | 0 |
| (0,0,2) | −0.05787469404117714 | −0.05787469404117714 | 0.2296195038822030 | 0.2296195038822030 |
| (1,0,0) | −0.2296195038822030 | −0.2296195038822030 | 0.1291407863503030 | 0.1291407863503030 |
| (1,0,1) | −0.1723085590923917 | −0.1723085590923917 | 0.1746428393232648 | 0.1746428393232648 |
| (−1,0,1) | −0.08642890842511770 | −0.08642890842511770 | −0.1746428393232648 | −0.1746428393232648 |
| (0,1,1) | −0.1723085590923917 | −0.1723085590923917 | −0.1746428393232648 | −0.1746428393232648 |
| (1,−1,2) | −0.03510592680664672 | −0.03510592680664672 | −0.06088446385832502 | −0.06088446385832502 |
| (1,1,1) | −0.2296195038822030 | −0.2296195038822030 | 0 | 0 |
| (1,1,0) | −0.1723085590923917 | −0.1723085590923917 | −0.08642890842511770 | −0.08642890842511770 |
| (2,1,−3) | −0.01298030431469680 | −0.01298030431469680 | 0.02411218699191539 | 0.02411218699191539 |
| (−3,1,4) | −0.006871530626365351 | −0.006871530626365351 | 0.01162225110839393 | 0.01162225110839393 |
| (4,−2,5) | −0.004719605719982176 | −0.004719605719982176 | 0 | 0 |

Maximum absolute V differences were 8.26 × 10⁻⁴⁰ or less for fcc and 4.45 × 10⁻⁴⁰ or less for hcp.

### Energy of a fixed projector throughout the zone

I used one state for each crystal. The occupied vectors are independent of k and each gets spin factor two.

* For fcc I took e₀ plus the eight nearest reciprocal waves, all divided by 3.
* For hcp I used (2e₀ + Σ sign(S_G)e_G)/4 on the twelve indices from the six basal nearest neighbors with third component ±1. Here S_G is the ionic structure factor. I also occupied (e₀₀₁−e₀₀₋₁)/√2 on disjoint support. Both vectors have norm one. Each projector respects the group action, including the hcp signs.

I summed the density by all ordered pairs of waves in each orbital, obtaining ρ₀ = 2 and 4, and 34 and 68 nonzero off-origin coefficients, respectively. I evaluated Σ V_G ρ_{−G} and ½ Σ h_G |ρ_G|² directly with G ≠ 0. For the kinetic energy the term linear in k averages to zero. I used the following whole-zone mean squares.

* In fcc units 2π/7.4 the first octant is the simplex of side intercept 3/2 less three caps of intercept 1/2. The integral of |x|² over a simplex of intercept d is d⁵/20. Translating a cap by one axis unit adds d⁴/12 + d³/6. Dividing the difference of the integrals by the octant volume 1/2 gives 19/32. Thus ⟨|k|²⟩ = 0.4280553406243102.
* The hcp basal hexagon splits into six triangles from the center, giving mean square radius 5R²/12 for circumradius R = 4π/(3a). Adding (π/c)²/3 gives 0.3120715348801014.

| Crystal and method | Kinetic | Ionic potential | Hartree including ½ | Total Ry/cell |
|---|---:|---:|---:|---:|
| fcc from (C) | 4.701099004049442 | −2.299246407747753 | 0.351199429534335 | 2.753052025836023 |
| fcc checker components | 4.701099004049442 | −2.299246407747753 | 0.351199429534335 | 2.753052025836023 |
| hcp from (C) | 6.024482571749551 | −2.957016556320608 | 0.337161227307931 | 3.404627242736874 |
| hcp checker components | 6.024482571749551 | −2.957016556320608 | 0.337161227307931 | 3.404627242736874 |

For the component comparison I used the direct ρ with the unrounded core V and h. I recovered the kinetic term by subtracting Σ v_G ρ_{−G} with the actual dyadic v from twice the weighted linear integral at s=0. The largest absolute total difference was 2.97 × 10⁻³² or less using midpoints. This comparison shares ρ. To exercise the checker's own density calculation too, I used the integer numerators of the vectors as columns scaled by 2³⁴ and constant diagonal frames with float normalization factors. I used (nk,nq) = (3,12) and (41,164), sufficient for every difference. I formed Grams with `core.grams`, integrated every wedge via `check.integrals` and combined the results with `core.shares`. I used `check.density_distance` for a and `core.potential` for s and v. On every stored G, |v_G − V_G − h_G s_G| was at most 6.75 × 10⁻¹⁸, below 2⁻⁵⁷.

| Input to the helper calculations | B₀ + a²/2 (midpoint) | Excess over direct trial energy |
|---|---:|---:|
| fcc, s = 0 | 2.753052025836270 | 2.46 × 10⁻¹³ |
| fcc, s = ρ/2 rounded to 2⁻⁵⁶ | 2.753052025836146 | 1.23 × 10⁻¹³ |
| hcp, s = 0 | 3.404627242736949 | 7.45 × 10⁻¹⁴ |
| hcp, s = ρ/2 rounded to 2⁻⁵⁶ | 3.404627242736911 | 3.72 × 10⁻¹⁴ |

Here a includes a conservative allowance. These are numerical comparisons of explicit states. B₀ + a²/2 by itself omits other allowances in Theorem B, and these positive-energy states were never used to claim a spectral gap or an enclosure of the infimum.

### Repeating the trial-data tests

Here is my generator with the log collection shortened. It uses only the two small certificates. Run in the working folder with the environment above. Supply one or more case names as arguments to select a subset. The two large files are never used by this loop.

```python
import io, lzma, zipfile, subprocess, sys, warnings
from pathlib import Path
import numpy as np
import check

ref={'fcc':('-1.40582179996821','-1.40582178656702'),
     'hcp':('-2.81185848654409','-2.81185843609208')}
F,H=(check.load('gaproute-'+s+'-small.xz')[0] for s in ref)
def si(d,i,x):
    s=check.unshuffle(d['s'],(-1,))
    s[i]=x
    return d | {'s':check.shuffle(s)}
def basis(d,u,sh,cs):
    return d | dict(columns=len(u),shift=np.array(sh),u=check.shuffle(u)) | {f'c{i}':c for i,c in enumerate(cs)}
def single(d):
    n=1 if d is F else 2
    return basis(d | dict(nk=1),np.array([[1]]),[34],[np.ones((1,1,1,n,1))]*(3 if n==1 else 1))
def raw(d):
    return check.unshuffle(d['u'],(int(d['columns']),-1))
def append(d,more,shifts):
    u=raw(d)
    cs=[np.pad(d[f'c{i}'], ((0,0),)*4+((0,len(more)),)) for i in range(3)]
    return basis(d,np.vstack((u,more)),np.r_[d['shift'],shifts],cs)
def ripple(a):
    e=np.zeros_like(raw(F)[0]); e[-1]=1
    d=append(F,e[None,:],[34])
    c=d['c0']
    z=np.zeros((42,*c.shape[1:]))
    z[:len(c)]=c
    z[41,0,0,0,-1]=a
    z[39,0,0,0,-1]=-a
    return d|{'c0':z}
def cases():
    f,h=single(F),single(H)
    yield 'B0','zero beta',F|dict(beta1024=0)
    yield 'Bmax','largest beta in range, 1024 Ry',F|dict(beta1024=2**20)
    yield 'Bover','one above beta limit',F|dict(beta1024=2**20+1)
    yield 'Smin','old signed hcp star, -2^63',si(H,3,-2**63)
    yield 'Slo','same star, -2^62',si(H,3,-2**62)
    yield 'Shi','same star, +2^62',si(H,3,2**62)
    yield 'Glide','hcp s(001) = 2^-56, forbidden',si(H,0,1)
    yield 'Ambig','hcp only s on N=32, odd components all zero',si(H|dict(s=np.zeros_like(H['s'])),1,2**54)
    yield 'Count','one fewer s representative',F|dict(s=F['s'][:,:-1])
    yield 'TinyQ','fcc nq=1, s has one entry',f|dict(nq=1,s=check.shuffle(np.array([0])))
    yield 'OneQ','fcc nq=3, one star s=0',f|dict(nq=3,s=check.shuffle(np.array([0])))
    yield 'TinyK','nk=0',f|dict(nk=0)
    yield 'Kmax','hcp nk=99999 with short u',h|dict(nk=99999)
    yield 'Qmax','hcp nq=99999 with short s',h|dict(nq=99999)
    yield 'Qover','nq=100000',f|dict(nq=100000)
    yield 'Rmax','999 columns, shift=34, last entry 3',basis(f,np.array([[2]]*998+[[3]]),[34]*999,[np.zeros((1,1,1,1,999))]*3)
    yield 'Rover','1000 columns',f|dict(columns=1000)
    for key,k,x in [('Neg',-1,1),('Over',35,1),('Wrap',34,2**62),('Imin',0,-2**63),('One',0,-2**35-1)]:
        yield 'U'+key,f'shift {k}, raw u={x}',f|dict(shift=np.array([k]),u=check.shuffle(np.array([[x]])))
    for key,x in [('NaN',np.nan),('Inf',-np.inf)]:
        yield key,'nonfinite frame',f|dict(c1=np.full((1,)*5,x))
    for deg in (-1,64):
        yield 'Axis'+str(deg),f'frame axis length {deg+1}',f|dict(c0=np.zeros((1,deg+1,1,1,1)))
    yield 'F32','frame float32',F|dict(c0=F['c0'].astype('f4'))
    yield 'BE','big-endian float64 frame',F|dict(c0=F['c0'].astype('>f8'))
    yield 'BEint','big-endian int64 shifts',F|dict(shift=F['shift'].astype('>i8'))
    yield 'U64','unsigned shifts',F|dict(shift=F['shift'].astype('u8'))
    yield 'DupBad','beta twice, zero last',F,0
    yield 'DupGood','beta twice, valid last, Fortran arrays', {k:np.asfortranarray(v) if v.ndim else v for k,v in F.items()}|dict(beta1024=0),int(F['beta1024'])
    yield 'Gap','beta=1 Ry, fcc L point',F|dict(beta1024=1024)
    yield 'Free','one column e0, c=1 on all wedges',f
    yield 'Rank','hcp, two identical occupied columns',h
    yield 'Border','fcc two distinct unit entries in one vector, S=2',basis(f|dict(nk=3),np.array([[1,1]+[0]*7]),[34],[np.ones((1,)*5)]*3)
    yield 'Huge','largest finite double in frame',f|dict(c0=np.full((1,)*5,np.finfo(float).max))
    yield 'Dense','all u entries -2^35, shift zero',basis(F,np.full_like(raw(F)[:1],-2**35),[0],[np.ones((1,)*5)]*3)
    yield 'AliasS','0.65 (T41-T39) in one extra direction',ripple(.65)
    yield 'AliasM','0.04 (T41-T39) in one extra direction',ripple(.04)
    yield 'ZeroS','reference s=0',F|dict(s=np.zeros_like(F['s']))
    nk=int(F['nq'])//4-1
    k=len(check.core.lattice(check.core.FCC,nk)[0])
    assert k < raw(F).shape[1]
    cut=F|dict(nk=nk,u=check.shuffle(raw(F)[:,:k]))
    yield 'FarS','fcc last star 2^62-1, K reduced to leave it beyond 2K',si(cut,-1,2**62-1)
    yield 'NearS','fcc first star 1-2^62',si(F,0,1-2**62)
    yield 'Odd','15 columns, frame times 1.41',basis(F,raw(F)[:-1],F['shift'][:-1],[1.41*F[f'c{i}'][...,:-1] for i in range(3)])
    u=raw(F)
    extras=np.zeros_like(u[:3]); extras[0]=u[0]; extras[1,0]=2; extras[2,-1]=-2**35
    d=append(F,extras,[F['shift'][0],34,0])
    for i in range(3):
        c=d[f'c{i}']; c[...,0]*=.5; c[...,-3]=c[...,0]
    yield 'Split','19 columns, split duplicate, +/-2^35 shifted endpoints, beta=1/1024',d|dict(beta1024=1)
    z=np.zeros((64,1,1,1,1)); z[0]=1; z[63]=np.nextafter(0.,1.)
    yield 'D63','degree 63 and smallest subnormal',f|dict(c0=z)
    e=append(F,u[:1],[F['shift'][0]])
    for i in range(3):
        c=e[f'c{i}']; c[0,0,0,0,0]+=8; c[0,0,0,0,-1]=-8
    yield 'Cancel','duplicate with coefficients offset by +8 and -8',e
    yield 'Half','halve s by arithmetic right shift',F|dict(s=check.shuffle(check.unshuffle(F['s'],(-1,))>>1))
    yield 'PerturbH','hcp both bands, sign flip band 1, asymmetric shear and 1.01 s',shear()
def shear():
    c=H['c0'].copy()
    c[...,0,:]*=-1
    c[...,1,:]+=.11*c[...,0,:]
    stars=check.unshuffle(H['s'],(-1,))
    return H|dict(c0=c,s=check.shuffle(np.rint(1.01*stars).astype(np.int64)))
def save(path,d,dup=None):
    b=io.BytesIO()
    np.savez(b,**d)
    if dup is not None:
        x=io.BytesIO();np.save(x,np.array(dup))
        with warnings.catch_warnings(), zipfile.ZipFile(b,'a') as z:
            warnings.simplefilter('ignore')
            z.writestr('beta1024.npy',x.getvalue())
    path.write_bytes(lzma.compress(b.getvalue(),preset=1))
from tempfile import TemporaryDirectory
with TemporaryDirectory(dir='.') as temp:
    for label,desc,data,*extra in cases():
        if len(sys.argv)>1 and label not in sys.argv[1:]:
            continue
        path=Path(temp)/'variant.xz'
        save(path,data,*extra)
        print(label,desc,flush=True)
        print('exit',subprocess.run([sys.executable,'check.py',str(path)]).returncode)
```


### Independent calculation for (C)

This is the standalone calculation. It can also print both potential columns from the comparison table using the list of indices below.

```python
"""Independent electronic trial energies, using Cartesian vectors and definition (C)."""
from decimal import Decimal as D, getcontext
from collections import defaultdict
from itertools import product
from functools import lru_cache
getcontext().prec=72
pi=D("3.141592653589793238462643383279502884197169399375105820974944592307816406286209")
zero=(0,0,0)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def cross(x,y):return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))
def lin(x,A):return tuple(dot(x,v) for v in zip(*A))
def cos(x):
    x=x%(2*pi)
    if x>pi:x-=2*pi
    if x<-pi:x+=2*pi
    y=t=D(1)
    for j in range(1,62):
        t*=-x*x/((2*j-1)*2*j); y+=t
    return y
def defC(kind):
    if kind=='fcc':
        A=[tuple(D('3.7')*(i!=j) for j in range(3)) for i in range(3)]
        ions=[zero]
        mean=(2*pi/D('7.4'))**2*19/32
    else:
        a=D('27.38').sqrt(); c=(D('27.38')*8/3).sqrt()
        A=[(a,0,0),(-a/2,a*D(3).sqrt()/2,0),(0,0,c)]
        ions=[lin((D(s)/3,2*D(s)/3,D(s)/4),A) for s in (1,-1)]
        mean=(2*pi/a)**2*5/27+(pi/c)**2/3
    cof=[cross(A[i-2],A[i-1]) for i in range(3)]
    vol=dot(A[0],cof[0])
    B=[tuple(2*pi*q/vol for q in v) for v in cof]
    @lru_cache(None)
    def evaluate(g):
        if g==zero:return D(0),D(0),D(0)
        G=lin(g,B); p=dot(G,G); r=D('0.2'); q=p*r*r
        sf=sum(cos(dot(G,t)) for t in ions)
        v=2*(-q/2).exp()*sf/vol*(-8*pi/p+((2*pi)**3).sqrt()*r**3*(D('-9.11202340')+D('1.69836797')*(3-q)))
        return p,v,8*pi/(vol*p)
    return vol,mean,evaluate
def state(kind):
    vol,mean,e=defC(kind)
    if kind=='fcc':
        one={zero:1}
        for x,y,z in product([-1,1],repeat=3):
            one[((y+z)//2,(z+x)//2,(x+y)//2)]=1
        bands=[one]
    else:
        one={zero:2}
        for i,j in [(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]:
            for k in [-1,1]:
                one[i,j,k]=1 if e((i,j,k))[1]<0 else -1
        bands=[one,{(0,0,1):1,(0,0,-1):-1}]
    rho=defaultdict(D)
    kinetic=2*len(bands)*mean
    for v in bands:
        n=sum(z*z for z in v.values())
        for i,x in v.items():
            kinetic+=2*x*x*e(i)[0]/n
            for j,y in v.items():
                rho[tuple(a-b for a,b in zip(i,j))]+=D(2*x*y)/n
    assert abs(rho[zero]-2*len(bands))<D("1e-65")
    ext=sum(x*e(g)[1] for g,x in rho.items())
    hartree=sum(x*x*e(g)[2]/2 for g,x in rho.items())
    return e,bands,rho,(kinetic,ext,hartree,kinetic+ext+hartree)
if __name__=='__main__':
    for kind in ('fcc','hcp'):
        print(kind,*defC(kind)[:2],*state(kind)[-1])

indices = [(0,0,1),(0,0,2),(1,0,0),(1,0,1),(-1,0,1),(0,1,1),
          (1,-1,2),(1,1,1),(1,1,0),(2,1,-3),(-3,1,4),(4,-2,5)]
for g in indices:
    print(g,*(defC(kind)[2](g)[1] for kind in ('fcc','hcp')))
```

The following companion code runs the comparison after the standalone calculation.

```python
# Append to the standalone calculation to compare with the checker.
import numpy as np
import core, check
from flint import arb, arb_mat, ctx
ctx.prec = 128
def mid(x):
    m,p = x.mid().man_exp()
    return D(int(m))*D(2)**int(p)
def VH(cr,g):
    m = sum(g[i]*cr.metric[i][j]*g[j] for i,j in product(range(3),repeat=2))
    phase = dot(g,cr.twelfths)%12
    return core.radial(cr,m)*core.structure(cr)[phase],core.coulomb(cr,m)
for name,nk in [('fcc',3),('hcp',41)]:
    cr = core.CRYSTALS[name]
    evaluate,bands,rho,terms = state(name)
    for p in indices:
        print(name,p,'core V and h',*map(mid,VH(cr,p)))
    V = sum((VH(cr,p)[0]*arb(str(r)) for p,r in rho.items() if p!=zero),arb(0))
    H = sum((VH(cr,p)[1]*arb(str(r))**2/2 for p,r in rho.items() if p!=zero),arb(0))
    g,n = core.lattice(cr,nk)
    u = np.array([[col.get(tuple(y),0)*2**34 for y in g] for col in bands],np.int64)
    c = np.diag([float(1/D(dot(v.values(),v.values())).sqrt()) for v in bands])
    frame = core.Frame(c[None,None,None,:,:])
    gw,_ = core.lattice(cr,4*nk)
    ids = {tuple(y):i for i,y in enumerate(gw)}
    ops = core.group(cr)
    reps = [tuple(y) for i,y in enumerate(gw) if i and min(ids[tuple(y@t)] for t in ops)==i]
    for f in [0,1]:
        stars = np.array([round(rho.get(p,D(0))*f*2**55) for p in reps],np.int64)
        pot = core.potential(cr,4*nk,stars)
        gr = core.grams(cr,pot,g,n,u)
        C,L = arb_mat(len(u),len(u)),arb(0)
        for w,b in zip(cr.wedges,core.shares(cr)):
            x,q,R,B = check.integrals(cr,w,gr,frame)
            L += 2*core.ball(b)*x
            C += B*core.ball(b)
        normU = core.upper(check.frobenius(gr.s-check.identity(len(u)))+1).sqrt()
        a,_ = check.density_distance(cr,pot,g,n,u,C,normU)
        if f==0:
            T = mid(L)-sum(rho.get(tuple(p),D(0))*int(v)/2**56 for p,v in zip(pot.g,pot.v))
            print(name,'components',T,mid(V),mid(H),T+mid(V)+mid(H))
        print(name,f,'density comparison',mid(L-pot.s_norm2/2+a*a/2)-terms[-1])
```

## Only read

I read `core.py`, `check.py`, the trial-data format in `make.py`, `test_gaproute.py`, `gap-route.md` and the relevant parts of `theorems.md` including (C), the two lattices and T10. I did not run the certificate maker or the repository test suite. The following points are my reading of the general argument. The examples above cover only particular inputs.

* **Gap and filling.** On the orthogonal complement of the columns of T, the added half TT* vanishes. The tail block needs a positive lower bound before division. Subtracting E/cQ, then bounding the error in the finite Schur complement by the squared Frobenius residual divided by the floor, goes in the lower-bound direction. The mesh loss is subtracted before testing positivity. The Cholesky factor is a proposal, with the residual checked in balls. Together H1 and H3 put the Fermi level at zero everywhere, as required when only the *mean* occupation is fixed.
* **Interpolation and integration.** For frame degree m in one variable, S has degree at most 2m and M at most 2m+2. The latter sets the 2m+3 transform size. The sign test adds a second-derivative allowance to the sampled maximum. The largest integrand degree including the Jacobian is at most 6m+6, within the 6m+7 exactness of 3m+4 Gauss nodes. No inverse Gram matrix is being integrated this way.
* **Integer ranges.** The slot test bounds the coefficient magnitude strictly below a quarter of the radix before the bias and rounding offset. The inner and outer Gram accumulations use separate applications of the chunk bound. An ordinary binary64 inner product has partial sums of magnitude at most 8192 × 2⁴⁰ = 2⁵³, followed by at most 256 chunks in int64, at most 2⁶¹ in magnitude. The random modular check would not by itself prove exactness. The density residual splits the two factors so each product is below 2⁵⁰ and there are at most 999 summands. The group sum is bounded before accumulation, and the final subtraction involving s uses Python integers.
* **Error direction.** The projector correction is positive with trace ‖F‖²_F. Each Fourier error is therefore bounded by twice that trace with spin. The density factorization error and the error in the proposed product are charged separately. When evaluating this mismatch, the code adds the full squared h-norm of s outside the difference sphere, where the trial density vanishes. Those modes also enter the reference energy and potential. The code subtracts the residual only from the lower end and adds the density mismatch only to the upper end. It charges the potential error on both sides. The returned outward ball endpoints are converted to exact fractions before decimal floor and ceiling.

## Not checked

* The exact ground energies remain unknown to me. I did not independently certify either full interval or recompute either full minimization. My independent energies are for explicit trial states.
* I did not exhaust the certificate space, run all allowed dimensions together, or try to exhaust memory. Kmax and Qmax test the largest in-range cutoffs with short payloads. Rmax exercises 999 columns through the shift and magnitude checks. These are early exits.
* I did not audit NumPy, BLAS, FLINT, Python or the archive libraries. The Gram argument assumes ordinary binary64 inner products. I did not establish that implementation property for every path.
* I did not independently prove the infinite-dimensional results, the complete tiling or the infinite potential tail. I did not evaluate ion energies, the difference of total energies, or the older bounds. No test-only switch was used to classify an interval.
