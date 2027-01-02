# The curvature of the projectors of silicon and sodium

2 January 2027. An addition to [no-gap-route.md](no-gap-route.md), which needs one number per crystal. Ry and bohr. V_nl(k) = P(k)hP(k)\* is the nonlocal part of the pseudopotential (GTH-PADE) on all plane waves, k in Cartesian coordinates.

**Theorem (proved; exact arithmetic).** For every k, every unit vector ξ and every f ∈ ℓ²(Λ\*),

d²/dt² ⟨f, V_nl(k+tξ)f⟩ ≤ C₂|f|², with

| | crystal | C₂ | at every k and ξ some f exceeds |
|---|---|---|---|
| Si, q4 | diamond, a = 10.26 bohr | **2.04246** | 2.042437 |
| Na, q1 | bcc, a = 4.2906 Å (1 bohr = 0.529177210903 Å) | **1.38603** | 1.38509 |
| Ar, q8, a check | fcc, a = 10.04 bohr | 1.9124496 | 1.9124495 |

The last column says that C₂ cannot be lowered by more than 2.3·10⁻⁵ for silicon and 9.4·10⁻⁴ for sodium. Argon's value is that of [our older proof](gap-route-projectors.md#2-the-curvature), which uses ball arithmetic and other bounds for the lattice sums. The sampled maxima of the float program, 2.0424493 and 1.3856280, lie between the two columns.

The program is [`experiments/nogap_curvature/curvature.py`](../experiments/nogap_curvature/README.md): Python's standard library, integers and fractions, a few seconds. It began as a script by the reviewer who attacked the no-gap note ([the report](../experiments/nogap_float/attack.md), its last part). We derived the argument again. The test of the matrices (step 2), the enumeration of the shells, the tail (step 5) and the lower bounds are ours. Nobody outside the team has read this version.

## Proof

**0. Columns.** Atom a has five columns, F_c(G+k)e^{−iG·r_a}/√Ω, where F_c is the Fourier transform ∫φ_c e^{−iq·x}dx of a real function with ∫φ_c² = 1. Let g_r(x) = (πr²)^{−3/4}e^{−|x|²/2r²}. Then, with the radii r_s and r_p,

φ = g_{r_s},  (4/(15r_s⁴))^{1/2}|x|²g_{r_s},  (2/r_p²)^{1/2}x_ag_{r_p} for a = 1, 2, 3.

The phases i^l of some conventions cancel in PhP\*. h is the same for each atom and does not couple atoms: [[h₁₁,h₁₂],[h₁₂,h₂₂]] for the two s columns and one number for the three p columns. The tables give h in Hartree; here **h is doubled**, to Ry.

V_nl contains the full p shell, so it does not change if the axes of the p columns are turned. For a given ξ we turn them, and the coordinates x, so that ξ is the third axis, z. The lattice turns too. Below it enters only through the lengths of its vectors, so one computation serves for all ξ.

**1. The second derivative.** A derivative of F along ξ multiplies φ by −iz. Let Z_j(k) have the columns made from z^jφ_c, j = 0, 1, 2. Then P = Z₀, P' = −iZ₁, P'' = −Z₂, and

V_nl'' = P''hP\* + 2P'hP'\* + PhP''\* = 2Z₁hZ₁\* − Z₂hZ₀\* − Z₀hZ₂\* = ZMZ\*,

with Z = (Z₀, Z₁, Z₂), 15 columns per atom, M₁₁ = 2h, M₀₂ = M₂₀ = −h, and zero elsewhere. The order is: column 5j + c for z^j and c = s₁, s₂, p_x, p_y, p_z. M is repeated for each atom.

**2. The matrix test.** Let G = Z\*Z, and let H, G₋ be real symmetric matrices, and x ≥ 0.

(a) *If G ≤ H, H > 0 and xH − HMH ≥ 0, then ZMZ\* ≤ x.* Multiply by H⁻¹ on both sides: M ≤ xH⁻¹. So ZMZ\* ≤ xZH⁻¹Z\*. The norm of ZH⁻¹Z\* is that of H^{−1/2}GH^{−1/2}, at most 1.

(b) *If G ≥ G₋ > 0 and v\*(xG₋ − G₋MG₋)v < 0 for some v, then ⟨f,ZMZ\*f⟩ > x|f|² for some f.* Take f = ZG⁻¹G₋v. Then Z\*f = G₋v, so ⟨f,ZMZ\*f⟩ = v\*G₋MG₋v > x v\*G₋v. And |f|² = v\*G₋G⁻¹G₋v ≤ v\*G₋v, because G⁻¹ ≤ G₋⁻¹.

H and G₋ below do not depend on k or ξ, so one test settles all of them.

**3. The Gram matrix.** By the Poisson sum, the entry of G for column i on atom a and column l on atom b is a sum over the differences d of atoms of kind b and atoms of kind a,

Σ_d (phase of modulus 1) · ∫ φ_i(x) φ_l(x+d) dx.

The term d = 0, for a = b, has phase 1. It gives the same real 15×15 matrix G₀ for each atom, with entries known up to one square root: integrals of polynomials with normal weight. All other terms are estimated. For an atom of silicon the differences are the vectors of the lattice and those of the lattice moved by (1,1,1)a/4 or, for the other atom, by the negative; the lengths are the same. So the count of d at each length is one list per crystal, and it is made by running through all integer vectors with |d|² ≤ 16 in units of a/4 (Si) or a/2 (Na, Ar):

| |d|² | 2 | 3 | 4 | 6 | 8 | 10 | 11 | 12 | 14 | 16 |
|---|---|---|---|---|---|---|---|---|---|---|
| Si | | 4 | | | 12 | | 12 | | | 6 |
| Na | | 8 | 6 | | 12 | | 24 | 8 | | 6 |
| Ar | 12 | | 6 | 24 | 12 | 24 | | 8 | 48 | 6 |

The tests build the same lists from the primitive vectors.

**4. One overlap.** Group the three p columns. Let two groups have radii r, r', the squares u = r², w = r'², t = u + w, degrees n₁, n₂ of polynomial including z^j, and constants C, C'. For unit vectors α, β in the groups, |Σα_cφ_c(x)z^j| ≤ C|x|^{n₁}g_r(x), since |z| ≤ |x| and |α·x| ≤ |x|. The product of the Gaussians at x and x + d is (2rr'/t)^{3/2}e^{−|d|²/2t} times the density of a normal vector with variance uw/t in each coordinate and mean −(u/t)d. So with P_n(b,v) = E|X|^{2n} for a normal X with |mean|² = b and variance v, Cauchy and Schwarz give for the norm of the block

A(d) = e^{−|d|²/2t} [ (2rr'/t)³ C²C'² P_{n₁}(u²|d|²/t², uw/t) P_{n₂}(w²|d|²/t², uw/t) ]^{1/2}.  (1)

P_n is a polynomial. Since ∂_vP = ½ΔP in the mean and Δ|x|^{2n} = 2n(2n+1)|x|^{2n−2},

P_n(b,v) = Σ_{j=0}^{n} binom(n,j) v^j b^{n−j} ∏_{i<j}(2(n−i)+1).

**5. The tail.** (1) is summed over the lengths of the table. Let |d|² = ns² with n ≥ 17, s the unit. There are at most (2√n+1)³ ≤ 27n² integer vectors of this length. All degrees are at most 4, so each factor 2(n'−i)+1 above is at most 9, and both arguments b are at most |d|²: P_{n'}(b,v) ≤ (ns²+9v)^{n'}. So the terms of length n add up to at most

f(n) = 27n² e^{−ns²/2t} [ (2rr'/t)³C²C'²(ns²+9v)^{n₁+n₂} ]^{1/2}.

n₁+n₂ ≤ 8, hence f(n+1)/f(n) ≤ ((n+1)/n)⁶e^{−s²/2t}. This falls with n. The program checks that it is at most ½ at n = 17; then the tail is at most 2f(17).

**6. From blocks to a diagonal.** Let A_{pq} be the sum of (1) over all d ≠ 0, tail included, for the groups p, q of one atom with all others. For positive weights W_p, each product satisfies 2|y_p||y_q| ≤ (W_q/W_p)|y_p|² + (W_p/W_q)|y_q|². (1) is symmetric in the two groups, so the sum of all terms d ≠ 0 has a form between ∓Σ_pΔ_p|y_p|², with

Δ_p = Σ_qA_{pq}W_q/W_p.

Any positive weights are allowed; ours are in the program. So G₀ − Δ ≤ G ≤ G₀ + Δ, repeated per atom. H = G₀ + Δ and G₋ = G₀ − Δ go into step 2. The allowances Δ (per group: s₁, s₂, p):

| | j = 0 | j = 1 | j = 2 |
|---|---|---|---|
| Si | 1.8·10⁻⁸, 2.2·10⁻⁷, 1.8·10⁻⁵ | 3.7·10⁻⁷, 4.9·10⁻⁶, 8.5·10⁻⁷ | 7.7·10⁻⁸, 1.1·10⁻⁶, 1.1·10⁻⁴ |
| Na | 1.0·10⁻⁶, 1.0·10⁻⁵, 3.2·10⁻³ | 2.9·10⁻⁵, 3.2·10⁻⁴, 2.5·10⁻⁴ | 8.6·10⁻⁶, 1.0·10⁻⁴, 5.0·10⁻² |

**7. Rounding.**

- Each entry of G₀ is the square root of a fraction, rounded down by less than 10⁻¹⁵. The error is symmetric with at most 15 entries in a row, so its norm is below 15·10⁻¹⁵. This is added to each Δ_p.
- Square roots in (1) and in the tail are rounded up. e^{−y} is replaced by one over a partial sum of the series of e^y, with y and every term rounded down: never too small.
- Δ_p is rounded up to a multiple of 10⁻¹⁶.
- The matrices of step 2 are then fractions. Elimination without exchange of rows, in exact fractions, with all pivots positive proves that a matrix is positive definite. For (b) the program shows that xG₋ − G₋MG₋ + 10⁻¹² is not positive definite, which gives a v with a strictly negative value. ∎

## What the tests show

[`tests/test_nogap_curvature.py`](../tests/test_nogap_curvature.py). The smallest constants that the program accepts are near 2.0424598 and 1.3860172. It refuses 2.04245 for silicon and 1.3858 for sodium. If the nearest shell is dropped, it accepts both, so the shells matter at this precision. The farther shells change less than our last digit, or nothing visible; a fault there is caught only by the enumeration. Each of these faults loses the upper or the lower test: −h for h, −h₁₂ for h₁₂, h in Hartree. A wrong h gives a proof for another potential, so **the upper test alone does not notice each fault**: −h for silicon and undoubled h for both crystals have a smaller constant, and only the lower test fails.

The second differences of V_nl of the float program, at random k and ξ, lie below C₂. The overlaps (1), the integrals in G₀, P_n and the tail are compared with direct sums and quadrature.

**Not checked:** that the table of pseudopotentials is free of misprints. Our numbers agree with its copy at the address in [the README](../experiments/nogap_float/README.md#inputs).
