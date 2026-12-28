# Several occupied bands at one k-point: the block forms of (6), (7) and (8)

2026-12-28. The bounds (6), (7) and (8) of [rhf-local-psp.md](rhf-local-psp.md) ("the helium note") are for N = 1 occupied band. Here are their
forms for N bands, for trial vectors that need not be orthonormal, and a checker for one k-point that uses them,
[`kpoint.py`](../experiments/rhfblock/kpoint.py), tested on helium in a cell with four atoms. There is no Brillouin-zone run and no energy here.

Labels: **[proven]** the proof is complete in this note, given what it cites; **[checked]** proven by the checker in a run; **[tested]** in floats or by a
test; **[estimate]** a float number that nothing certifies. A primed number is an equation of [rhf-kgrid-3d.md](rhf-kgrid-3d.md).
A second reader, a language model, has gone through it (section 9, item 1); what changed is listed at the end.

**Result.** The block form of (6) that we expected is correct, and it holds for any independent trial vectors with their Gram matrix in it (section 4). At three k-points of the four-atom cell the checker proves that exactly 4 levels lie below the gap and encloses their
sum to 2.3e-6 to 2.7e-6 Ry [checked, given (3)' and FLINT], 1.00 to 1.18 times the summed widths of four one-band calculations. It takes about 100 CPU seconds per k-point. The six controls with a criterion came out as required.

## 1. Setting

Fix k. H = T + W on ℓ²(k + Λ*), T diagonal with entries T_K = u|K|², u = (2π/a_lat)², W multiplication by a real function that is a finite trigonometric sum. So H is
self-adjoint and bounded below with discrete spectrum lambda_1 ≤ lambda_2 ≤ …, counted with multiplicity. Its form domain is
𝒬 = {x : sum_K |K|² |x_K|² < ∞}, and

    lambda_j = min over subspaces 𝒮 ⊂ 𝒬 with dim 𝒮 = j  of  max over x ∈ 𝒮, |x| = 1  of ⟨x, Hx⟩.      (MM)

X is a matrix with N columns in finitely many plane waves, *linearly independent and otherwise arbitrary*. Put

    Γ = X*X > 0,      M = X*HX,      ran X = {Xβ : β ∈ ℂᴺ}.

The numbers θ_1 ≤ … ≤ θ_N with det(M − θΓ) = 0 are the Ritz values. For orthonormal columns, X = V, Γ = 1, and M is the matrix of the task. HX has finitely many plane waves, because W does.

We assume (3)' at this k: H ≥ aT − b as forms on 𝒬, with 0 < a < 1.

## 2. The count: block form of (7) [proven]

**Statement.** Let c > 0 and let nu be real. Then

    H + c XX* − nu ≥ 0 on 𝒬   ⟹   ⟨y, Hy⟩ ≥ nu |y|² for y ∈ 𝒬, y ⊥ ran X   ⟹   lambda_{N+1} ≥ nu.      (7N)

*Proof.* XX*y = 0 for y ⊥ ran X: the first arrow. A subspace 𝒮 ⊂ 𝒬 of dimension N + 1 contains a y ≠ 0 orthogonal to the N columns, so its maximum in (MM) is at least nu. ∎

Neither orthonormality nor independence of the columns is used.

**Gap condition [proven].** Let Γ > 0, let all Ritz values be ≤ mu − g, and let (7N) hold with nu ≥ mu + g, g > 0. Then exactly N levels lie below mu, and none in (mu − g, mu + g).

*Proof.* ran X has dimension N, because Γ > 0, and on it ⟨x, Hx⟩ ≤ θ_N |x|². By (MM) lambda_N ≤ θ_N ≤ mu − g. And lambda_{N+1} ≥ nu ≥ mu + g. ∎

Here Γ > 0 is needed: with dependent columns the dimension is smaller and the "at least N" fails.

**How close to 1 must Γ be?** For the truth of these statements, not at all. For their hypothesis there is a price. Testing (7N) with x = Xβ gives the necessary condition

    β*(M + c Γ² − nu Γ)β ≥ 0   for all β.

For an eigenvector β of Γ with eigenvalue γ it reads c γ ≥ nu − β*Mβ/(β*Γβ), and the right side is at least nu − θ_N. With c fixed that fails once γ is small enough. So nearly dependent columns are refused, unless c is made large, and a large c makes λ below large if
the trial vectors have a part in Q_2. For Γ = 1 the test with the lowest Ritz vector gives c ≥ nu − θ_1. For helium with nu = 0.625 that is c ≥ (0.625 + 0.3306)/0.7209 = 1.326 in units of u at k = 0, and 1.24 and 1.06 at the other two points of section 8 [estimate]; we use 3.

## 3. The hypothesis of (7N) in the full space: block form of (8) [proven]

P is the set T_K ≤ E, with n elements, Q_1 the set E < T_K ≤ F, Q_2 the rest, Q = Q_1 ∪ Q_2, with F ≥ E and aE − b − nu > 0. X_P is the block of the rows in P, and so on. Put D = aT − b − nu on Q, a positive diagonal, and
B_1 = W_{P,Q_1} + c X_P X_{Q_1}*, D_1 = D on Q_1.

**Statement.** H + c XX* − nu ≥ 0 holds if S_1 − λ ≥ 0, with

    S_1 = (H − nu)_PP + c X_P X_P* − B_1 D_1⁻¹ B_1*,
    λ   = (w_2 + c ‖X_P‖ ‖X_{Q_2}‖)² / (aF − b − nu),      w_2² = n sum_G |W_G|² − ‖W_{P, P ∪ Q_1}‖_F²,      (8N)

where ‖·‖ is the spectral norm. Both norms may be replaced by upper bounds, and the checker uses

    ‖X_P‖² ≤ min( ‖X_P‖_F², max_i sum_l |Γ_il| ),      ‖X_{Q_2}‖² ≤ ‖X_{Q_2}‖_F² = Tr Γ − ‖X_{P ∪ Q_1}‖_F².

*Proof.* Let x ∈ 𝒬, with parts p and q. In c|X*x|² + ⟨x, (H − nu)x⟩ the Q–Q part is ⟨q, (H − nu)q⟩ + c|X_Q* q|² ≥ ⟨q, Dq⟩ by (3)' applied to the vector q alone, which is in 𝒬. The mixed part is
2 Re⟨p, Bq⟩ with B = W_PQ + c X_P X_Q*, a bounded operator. Completing the square, the whole is at least ⟨p, S p⟩ with S = (H − nu)_PP + c X_P X_P* − B D⁻¹ B*.
D is diagonal, so B D⁻¹B* = B_1 D_1⁻¹B_1* + B_2 D_2⁻¹B_2*, and D ≥ aF − b − nu ≥ aE − b − nu > 0 on Q_2. The middle step is F ≥ E; it makes the denominator of λ positive. Hence S ≥ S_1 − ‖B_2‖²/(aF − b − nu). Finally
‖B_2‖ ≤ ‖W_{P,Q_2}‖_F + c‖X_P X_{Q_2}*‖ ≤ w_2 + c‖X_P‖‖X_{Q_2}‖; every row of W over the full lattice has squared norm sum_G |W_G|², which gives w_2.

The norms: X_P*X_P ≤ X*X = Γ, so ‖X_P‖² = ‖X_P*X_P‖ ≤ ‖Γ‖, which for a Hermitian matrix is at most the largest row sum of moduli. The rest is the Frobenius norm. ∎

*F ≥ E cannot be dropped.* Take W = 0, k = 0, u = 1, a = 1/2, b = 0, nu = 1/4, E = 3/4, F = 0, c = 1 and one column with entries 1/4 at K = 0 and 1 at (1,0,0). Then aE − b − nu = 1/8, but λ = −1/4 and S_1 − λ = 1/16 > 0, while the form is −3/16 at K = 0.
The checker refuses F < E, and separately aF − b − nu ≤ 0.

For orthonormal columns ‖X_P‖ ≤ 1 for every N, so N enters λ only through the high part of the trial vectors; in the bound the checker uses, by the root of a sum of N squares.

**Rounding.** As in section 7 of the helium note: P-rows of B = W + c XX* are rounded, the change of the full operator has norm at most ε = (|E_1|_F² + 2|E_2|_F²)^{1/2}, and ε is added to nu before the Schur complement. The bound on one entry
is that of the old checker (half a unit of 2^−44 for c XX*, half a unit of 2^−28 for B), since the sum of the N products is formed exactly before it is rounded. This needs |sum_i c x_{Ki} x_{K'i}| < 2^63; by Cauchy–Schwarz each partial sum is at most
c max_K sum_i x_{Ki}², and the checker requires this to be ≤ 2^62.

## 4. The lower bound on the sum: block form of (6) [proven]

**Statement.** Let Γ > 0 and let nu be such that ⟨y, Hy⟩ ≥ nu|y|² for y ∈ 𝒬, y ⊥ ran X. Let s be real with

    s Γ − M ≥ 0,      that is, s ≥ θ_N,

let 0 ≤ σ ≤ 1, and suppose

    A_K = σ (a T_K − b) + (1 − σ) nu − s > 0      for all K.

Let Λ' be any N×N matrix, R = HX − XΛ', and R_K its row K (finitely many are not zero). Then

    lambda_1 + … + lambda_N  ≤  Tr Γ⁻¹M,
    lambda_1 + … + lambda_N  ≥  Tr Γ⁻¹M − sum_K (R_K Γ⁻¹ R_K*) / A_K.      (6N)

More precisely, lambda_j ≥ κ_j for each j ≤ N, where κ_1 ≤ … ≤ κ_N are the eigenvalues of the pencil (M − R*A⁻¹R, Γ).

*Proof.* **The square.** Let x ∈ 𝒬. Since Γ > 0 there are unique β ∈ ℂᴺ and y ⊥ ran X with x = Xβ + y, and y = x − Xβ is in 𝒬. For such y, X*y = 0, so

    ⟨Xβ, Hy⟩ = ⟨HXβ, y⟩ = ⟨Rβ, y⟩ + ⟨XΛ'β, y⟩ = ⟨Rβ, y⟩,

whatever Λ' is. (The first equality is that of the form, as Xβ is a finite sum of plane waves and so in the domain of H.) On y we have two lower bounds: ⟨y, Hy⟩ ≥ ⟨y, (aT − b)y⟩, which holds on all of 𝒬, and ⟨y, Hy⟩ ≥ nu|y|², which holds **only** for y ⊥ ran X. The average with weights
σ and 1 − σ gives ⟨y, (H − s)y⟩ ≥ ⟨y, Ay⟩. A_K does not decrease with |K|, so A has a positive lower bound and A⁻¹ is bounded. As |x|² = β*Γβ + |y|²,

    ⟨x, Hx⟩ − s|x|²  =  β*(M − sΓ)β + 2 Re⟨Rβ, y⟩ + ⟨y, (H − s)y⟩
                     ≥  β*(M − sΓ)β + 2 Re⟨Rβ, y⟩ + ⟨y, Ay⟩  ≥  β*(M − sΓ − R*A⁻¹R)β.

**The comparison operator.** With M_1 = M − R*A⁻¹R this reads ⟨x, Hx⟩ ≥ β*M_1β + s|y|² =: 𝔟(x). 𝔟 is a bounded Hermitian form on all of ℓ². It is the orthogonal sum of its part on ran X and s times the identity on the complement. On ran X its eigenvalues are those of
the pencil (M_1, Γ), κ_1 ≤ … ≤ κ_N. **The ordering.** M_1 ≤ M ≤ sΓ, so κ_N ≤ s. The N lowest eigenvalues of 𝔟 are therefore κ_1, …, κ_N, and not copies of s. By (MM) for H, by 𝒬 ⊂ ℓ², and by the min-max formula for 𝔟,

    lambda_j  ≥  min over 𝒮 ⊂ ℓ², dim 𝒮 = j  of  max over 𝒮 of 𝔟  =  κ_j,      j = 1, …, N.

The sum of the κ_j is Tr Γ⁻¹M_1 = Tr Γ⁻¹M − Tr Γ⁻¹R*A⁻¹R, and A is diagonal, so the last trace is sum_K R_K Γ⁻¹R_K*/A_K.

**The upper bound.** (MM) with subspaces of ran X gives lambda_j ≤ θ_j, and the sum of the θ_j is Tr Γ⁻¹M. ∎

**With orthonormal columns** and Λ' = M this is what the task expected, lambda_1 + … + lambda_N ≥ Tr M − sum_K |R_K|²/A_K with |R_K| the norm of row K. The expected route was right. What we add is the general Γ, that Λ' is free, and
the bound for each level.

**Remarks.**

1. *What if s is too small?* If s < κ_N the argument gives lambda_j ≥ min(κ_j, s) only, and the sum in (6N) is not proven. s ≥ κ_N would be enough. We ask for s ≥ θ_N because it is checked without R.
2. *Clusters do no harm.* Nothing is divided by a distance between two of the N levels. The distances that enter are in A_K: from s, the top of the block, to nu and to aT_K − b. A degenerate level must be inside the block as a whole. If it is cut, nu ≤ lambda_{N+1} = lambda_N ≤ s, and then A_K > 0 fails at
   σ = 0; for any σ, (7N) cannot hold together with the gap condition nu > U ≥ s.
3. *One s for all bands* is the price of the block: A_K contains the highest Ritz value, where N separate bounds would each have their own.
4. Both the operator and the vectors are real here (W is even), so the checker works with real matrices. The eigenvalues are the same over ℝ and ℂ.

## 5. Rational data, and what the checker needs for vectors that are not orthonormal [proven]

The columns of X are integer vectors (float vectors times 2^30, rounded). **The checker neither normalises nor orthogonalises them, and needs no bound on Γ − 1.** Every quantity in (6N) and (8N) is invariant or meaningful for the integer X itself:

| what | how it is established |
|---|---|
| Γ, M | exact: sums of products of integers; M over the denominator m² 2^44 |
| Γ > 0 | all pivots of the exact elimination (Fractions) are positive |
| s ≥ θ_N | s is a rational guess from floats; sΓ − M > 0 by exact pivots |
| Γ⁻¹ | exact inverse, multiplied back |
| R | HX − XΛ', exact, with Λ' the exact Γ⁻¹M rounded to rationals. (6N) allows any Λ', so this rounding needs no error term |
| Tr Γ⁻¹M | an exact rational number, the upper end |
| A_K > 0 for all K | at the smallest \|K\|² of the lattice, as in the helium note, and on the support of R |
| the c of (8N) | c' = c 2^−60, so that c' XX* is about c times a projection if the scaled columns X/2^30 are nearly orthonormal, as ours are; this is not assumed. (7N) and (8N) hold for any positive number |

*Why this suffices.* (7N), (8N), the gap condition and (6N) were stated and proven for independent columns with their own Γ. Apply them to H_rat, the operator with rational coefficients of the helium note. ∎

**From H_rat to H.** δ bounds the norm of H/u − H_rat, so each lambda_j moves by at most δ and the sum of N by at most Nδ. The checker uses nu/u + δ and b/u + δ for H_rat, tests u(s + δ) ≤ U, and returns

    [ u (l_rat − Nδ),  u (Tr Γ⁻¹M + Nδ) ].

If Γ is close to singular, the statements stay true but the proof attempt is likely to fail (section 2). In particular a trial space spanned by nearly parallel vectors may be the right one, and is then refused, which is allowed.

## 6. Where N enters, and N = 1

| quantity | N = 1 | N bands |
|---|---|---|
| what is enclosed | lambda_1 | the sum of the N lowest; also each of them (κ_j ≤ lambda_j ≤ θ_j), which the checker does not print |
| A_K | ū subtracted | s ≥ θ_N subtracted: the top of the block, for all bands |
| numerator | \|r_K\|²/\|v\|² | R_K Γ⁻¹R_K*, a sum over N bands |
| δ | δ on each side | Nδ on each side |
| w_2² | a sum over n rows | the same formula; no N. But n, and so w_2², grows with the volume of the cell, and so does N in most comparisons |
| ‖X_P‖ | ≤ \|v\| | ≤ ‖Γ‖^{1/2}; for scaled columns X/2^30 that are nearly orthonormal, near 1 for every N |
| ‖X_{Q_2}‖ | \|v_{Q_2}\| | at most the root of the sum of N squares, which is what the checker uses |
| ε | n and the number of waves | the same; no N |
| nu | below lambda_2 | below lambda_{N+1} |
| overflow | c x² ≤ 2^62 | c sum_i x_{Ki}² ≤ 2^62 |

*For N = 1 [proven]:* Γ = |v|², M = |v|²ū, θ_1 = ū; with s = ū and Λ' = u', (6N) is lambda_1 ≥ ū − |v|^{−2} sum_K |r'_K|²/A_K, which is (6) as the helium note uses it, and (7N), (8N) are (7), (8) with ‖X_P‖ = |v_P|. A test runs both programs on one k-point of
the fcc cell: n, the number of waves, ε, a and σ are equal, λ and the margin agree to 1e-18 and 1e-9, and l to 1e-8 Ry or better, since our s is about 2^−30 above ū **[tested]**.

## 7. The test case: folding

Helium, fcc, a_lat = 7.4 bohr, in the simple cubic (sc) cell of the same a_lat: 4 atoms, N = 4. The density is the same `rho.json`, so W is the same function of r.

**Folding [proven].** The reciprocal lattice of the sc cell is ℤ³ (in units 2π/a_lat). That of the fcc cell, Λ*, is the set of triples that are all even or all odd. Λ* has index 4 in ℤ³, with the cosets of 0, (1,0,0), (0,1,0), (0,0,1): subtract from G the vector (G_3, G_3, G_3) ∈ Λ*; the rest (p, q, 0)
is, modulo (2ℤ)³ ⊂ Λ*, one of (0,0,0), (1,0,0), (0,1,0), (1,1,0), and (1,1,0) = (1,1,1) − (0,0,1) lies in the coset of (0,0,1). No difference of two of the four vectors is in Λ*. W_G = 0 for G ∉ Λ*, so W couples only waves of one coset, and

    H^sc(k)  =  the direct sum of H^fcc(k + d) over d = 0, (1,0,0), (0,1,0), (0,0,1).

So the levels at k are those of the four fcc points together. For k = j/40 the four points are j + 40d, over 40: since 40 is even, d·40 ∈ Λ* and the parity of j does not change, so they are points of the 40³ grid of the fcc run if j is. At k = 0 they are Γ and the three X points.

**(3)' in the sc cell [proven].** (3)' for a and b holds at every k of the fcc cell, for this W [checked, helium note, section 8]. It is an inequality between forms, so it holds for the direct sum. This is a proof *about the hypothesis*. The checker does not use the splitting: it treats the full
matrix, and its trial vectors are mixed by a 4×4 rotation without zeros, so that each column has parts in all four cosets. The rotation does not couple the cosets: it leaves XX* unchanged, so in exact arithmetic XX* stays block diagonal like W, and only the rounding of X adds entries between them.

**The imported functions, and why they are valid here.** The frozen [`rhfpsp/kpoint.py`](../experiments/rhfpsp/kpoint.py) is written for Λ*.

| imported | why its hypotheses hold |
|---|---|
| `Potential` | lists the G ∈ Λ* with \|G\|² ≤ 1248 and the integers w_G. As a function on ℤ³ that is all of W, zero elsewhere. δ = sum of moduli of the differences bounds a multiplication operator, on any lattice; `square` = sum w_G² is the squared norm of a row over ℤ³ too, as the other coefficients are 0; `modulus` likewise; τ is about the function V. The volume in (1) is that of the fcc cell, and must be: the coefficient of the same function does not depend on the cell |
| `ball`, `above`, `common`, `within`, `need`, `need_k` | no lattice |
| `square_sum`, `rounding_norm`, `cholesky_margin` | statements about arrays and matrices. `square_sum` wants rows shorter than 2^15; we have 35,000 columns and call it on pieces of 2000 |
| `choose` | untrusted; any (a, b, σ) it returns is checked |
| `show`, `errors`, `header`, `read_rho`, `Solver` | printing, input and trial vectors |
| `check` | only for the reference, on the fcc lattice it was written for |

**Written anew**, because the old ones know about parity or primitive coordinates: the list of waves and its count (`SC`), the box of positions, the convolution, the matrix of (8), the residual, (6), and `check`. The smallest |K|² is looked for among the waves with |K|² ≤ 3; the covering radius of ℤ³ has square 3/4, so the list is not empty and contains it.
The driver also asserts that the four fcc lists, shifted, tile the sc list exactly.

**Not ported:** the density of the trial state. An energy needs it, one k-point does not.

## 8. Results

The [plan](../experiments/rhfblock/PLAN.md) was committed before the first run (30d020c), the checker before the first run on this case (d0a6307). No parameter was changed afterwards, and the repetition with F = 624 that the plan allowed was not needed.

    uv run experiments/rhfblock/kpoint.py check 40 0,0,0 13,7,3 20,20,20
    uv run experiments/rhfblock/kpoint.py controls

The output of the two runs is in [`results.txt`](../experiments/rhfblock/results.txt).

Pairs (a, b) = (0.35, 1.48) in (6) and (0.65, 5.0) in (8), nu = 0.625, U = −0.082 (mu = 0.2715, g = 0.3535), c = 3, E = 42, F = 416. Energies are in Ry, except that E and F bound |K|² (K in units of 2π/a_lat) and c is in units of u, for columns scaled by 2^−30. Lower bounds are rounded down and upper bounds up. All rows are **[checked]**, *given* (3)', except the times and the ratio of the widths.

| k = j/40 | (0,0,0) | (13,7,3) | (20,20,20) |
|---|---|---|---|
| fcc points | Γ, 3 X | general | 4 L |
| exactly 4 levels below mu, none in (−0.082, 0.625) | proven | proven | proven |
| sum of the 4 levels ≥ | −0.5983996226 | −0.6122268627 | −0.5648764993 |
| sum of the 4 levels ≤ | −0.5983969476 | −0.6122243898 | −0.5648742444 |
| width | 2.68e-6 | 2.48e-6 | 2.26e-6 |
| reference, lower end | −0.5983992241 | −0.6122265877 | −0.5648764992 |
| reference, upper end | −0.5983969476 | −0.6122243898 | −0.5648742444 |
| reference, width | 2.28e-6 | 2.20e-6 | 2.26e-6 |
| ratio of the widths (allowed: 1.5) | 1.175 | 1.125 | 1.000 |
| enclosures overlap | yes | yes | yes |
| n, elements of Q_1 | 1189, 34396 | 1146, 34408 | 1088, 34312 |
| margin (lowest eigenvalue of S_1 − λ) in Ry ≥ | 0.173 | 0.131 | 0.00809 |
| λ in Ry ≤ | 0.00247 | 0.00230 | 0.00211 |
| rounding of B; Cholesky residual, in Ry ≤ | 1.23e-5; 2.69e-7 | 1.21e-5; 2.54e-7 | 1.17e-5; 2.45e-7 |
| σ in (6) | 21/64 | 11/32 | 25/64 |
| CPU s: (6), (8), both | 40, 63, 103 | 41, 62, 103 | 40, 55, 94 |

The CPU times are for the block calculation, one BLAS thread, on a machine that was overloaded (load 9 to 13 on 4 CPUs), so they are not a benchmark. With the four reference calculations a point took 4 to 6 minutes on the clock. Peak memory of the process 1.2 GB.

**Against the plan.** All three points pass all three criteria. The width at k = 0, 2.68e-6, is above the range of 1.5e-6 to 2.5e-6 Ry we had written down as expected; the criterion was the ratio, and that is inside its expected range at all three points. At (20,20,20) the four levels are equal by symmetry, so s is approximately each band's own Ritz value, and
the formulas give approximately the same lower end. The printed lower ends differ by one unit in the last digit, 1e-10 Ry.

**The upper ends agree almost by construction**, and are not evidence: both calculations start from the same float vectors, and an exact rotation does not change the trace. Ours are renormalised and rounded again, so the agreement is approximate; it is seen in all ten printed digits. What the comparison tests is the lower end and the count: the wave list, the full matrix, the residual, (6N) and (8N) are new code.

### Controls, at k = 0

| | what was changed | required | outcome |
|---|---|---|---|
| 1 | N = 3, the third X level left out | refused | refused: matrix not positive, lowest eigenvalue about −1.10 u |
| 2 | nu = 0.803827, 0.002 above the float value of the fifth level, 0.801827 | refused | refused: matrix not positive, about −0.0065 u |
| 3 | fourth column = the first | refused | refused: Gram matrix not positive definite |
| 4 | fourth column = the first + noise of size 1e-6 | refused | refused: largest Ritz value about 359 Ry, above U |
| 5 | fourth column = the first + 1e-6 times the fourth | refused | refused: largest Ritz value about −0.068 Ry, above U |
| 6 | rho at (1,1,1) + 1e-5, b + 1e-4 | proven, misses the reference | proven, [−0.5983787506, −0.5983760753]; misses it: shifted by 2.1e-5 against the unperturbed enclosure, gap between the intervals 1.8e-5 |
| 7 | the same with 1e-6 | no criterion | proven, [−0.5983975354, −0.5983948604]; overlaps the reference: the shift, 2.1e-6, is below the widths |

Control 4: the noise is the direction that the fourth column adds to the span, and its kinetic energy is large. Control 5 refuses a statement that is true before rounding: the rounding of the vectors to 2^−30 spoils a direction that is only 1e-6 long. It shows that nearly parallel vectors cost strength, not correctness.

**What the comparison can see.** An error in the lower end is visible in the overlap only once it raises that end by more than (upper end of the reference − lower end of the block): 2.68e-6, 2.48e-6 and 2.26e-6 Ry at the three points. These are the widths, because the upper ends coincide. A smaller one is **not** visible, nor is one that lowers the end; that only costs width.
An error that shifts the whole enclosure is visible from the same sizes upwards, and from 2.28e-6, 2.20e-6 and 2.26e-6 Ry downwards. The agreement of the lower ends at (20,20,20), the comparison with N = 1
and the tests on small matrices with known eigenvalues speak against an unseen error, but they are tests.

**Tests** ([`test_rhfblock_kpoint.py`](../tests/test_rhfblock_kpoint.py), 22, about 22 s): (6N) and (8N) on small matrices with known spectra, also with degenerate levels and columns that are far from orthonormal; N = 1 against the frozen checker; the folding; the refusals; one k-point with a small cutoff from end to end.

## 9. Least certain

1. **The ordering step of section 4** is the one we would read first: that the N lowest eigenvalues of the comparison form are the κ_j. It needs M − R*A⁻¹R ≤ sΓ and nothing on the size of R, and it compares min-max values over 𝒬 with those over all of ℓ². We believe it is complete. A second reader, a language model from another family, rederived sections 2 to 4: it found that (8N) was stated without F ≥ E, and no error in the results. It could not run the checker, as the packages and the density were missing. No human outside the team has read this note.
2. **(3)' is inherited, not proven here.** The checker prints it as an assumption. It rests on the fcc run of the helium note and on the direct sum of section 7. For a crystal that is not a smaller cell in disguise it would need its own proof, at the k = 0 of the large cell, and we expect the matrix to be about N times as large at the same cutoffs.
3. **Shared parts.** `Potential`, `square_sum`, `cholesky_margin` and FLINT are common to both calculations. An error in them would not show in the comparison. (The potential of the helium note was compared with a separate code there.)
4. **This is an easy case for several bands.** The four bands come from four uncoupled blocks. The checker does not use that, and each column has parts in all four cosets, but up to rounding its matrices are still block diagonal: a real coupling between the blocks was not tested. The *trial vectors* came from the small cells, so nothing is shown about finding good vectors in a cell with strong coupling, and nothing about a small gap.
5. **λ.** At (20,20,20) nu is 0.0104 Ry below the next level [estimate], and λ takes up to 0.00211 of it. w_2 is a Frobenius norm over n rows, so we expect it to grow with the volume at fixed cutoffs, and a larger cell to need a larger F or a better bound for ‖W_{P,Q_2}‖. We have not tested this.

**Not done:** any other k-point, a Brillouin-zone integral, an energy, the density of the trial state for N > 1, an optimisation of the time. The enclosures of the single levels (κ_j) are proven above but not computed.

**Corrected on 28 December 2026**, after the second reading. No result, parameter or line of the checker's code changed. The earlier version stated (8N) without F ≥ E, which is false; the checker always required it. It gave the margins in Ry as if in units of u, and rounded some bounds the wrong way.
For control 2 it gave the estimate of the fifth level as the nu that was passed. It said that the rotation couples the four cosets, which it does not, and called equalities exact that hold up to rounding. It called c > 1.33 necessary without saying at which k, and took bounds on norms, and expectations about larger cells, for facts.
