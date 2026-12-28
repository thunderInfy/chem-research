# A published local pseudopotential: fcc helium, tail bounds and go / no-go

2026-12-28. This asks whether the full-zone energy enclosure of [rhf-kgrid-3d.md](rhf-kgrid-3d.md) ("the k-grid note"), built on
[rhf-3d.md](rhf-3d.md) ("the 3D note"), also works for a published pseudopotential, whose Fourier coefficients never end. Section 7
has a checker for one k-point, section 8 the checker for the energy per cell. It has run at 18 of the 1240 k-points only, so there is no certified energy here.

**What a certified number would mean.** It would be about one stated model: reduced Hartree–Fock, so no exchange and no correlation; a
pseudopotential that was fitted for LDA, not for this model; one atom per fcc cell, nuclei fixed. It would not be the energy of solid helium.

**Answer: go**, for helium at a = 7.4 bohr. **[estimate]** A width of about 5.7e-4 Ry per cell for about 2.1 CPU-hours (1.6 to 3.0) and a certificate of
34 kB. The time is extrapolated from the checker of section 8, with real enclosures, at 18 k-points. The bar was 1e-3 Ry, 4 CPU-hours and 5 MB.

- The endless potential is the easy part. Cutting it at |G| = 30 bohr⁻¹ costs 4.41e-5 Ry of width (rounded up) and one line of proof.
- The short core does need 600 Ry and 25,000 plane waves, but only for the trial vector, which never enters a matrix. The matrices have
  n ≈ 290 at each of 1240 k-points, and n = 2229 a few times in total. This needs two bounds that the earlier notes do not have,
  (6) and (8). With the lower bound of the 3D note it would be n ≈ 10,000 at every k-point.
- The k-grid is what costs: m = 36.

Labels: **[proven]** on paper here, **[tested]** in floats, **[estimate]** float numbers that nothing certifies, **[conjectured]** neither. The
proofs have been read once by a second reader, a separate model (OpenAI gpt-6.3-astra, effort high) that saw this note, the k-grid note and the 3D
note and nothing else of the repository. It found no error in the bounds (1), (2), (6) to (9); the points it raised are corrected below. That is a
reading, not a formal proof, and it did not cover sections 3, 7 and 8, the older notes or any code. The float script is [`estimate.py`](../experiments/rhfpsp/estimate.py),
the checker [`kpoint.py`](../experiments/rhfpsp/kpoint.py); **[checked]** marks what the checker proved in a run. A prime marks an equation of the
k-grid note: (3)' is its (3).

## 1. The model

**Parameters.** Hartwigsen, Goedecker and Hutter (1998), table I, and the CP2K file `GTH_POTENTIALS`, entry `He GTH-PADE-q2`:

| | Z | r_loc (bohr) | C1 (Ha) | C2 (Ha) | nonlocal part |
|---|---|---|---|---|---|
| table I | 2 | .200000 | −9.112023 | 1.698368 | no row; the caption says only nonzero parameters are shown |
| CP2K | 2 | 0.20000000 | −9.11202340 | 1.69836797 | 0 projectors |

They agree to the digits of the table. So the potential is purely local and the core radius is 0.2 bohr, as expected. The 1996 paper (Goedecker,
Teter and Hutter) has the functional form but no helium row in its LDA table, so the 1998 paper is the source. We use the CP2K digits.

**Fourier coefficients.** In Hartree, V(r) = −(Z/r) erf(r/(√2 r_loc)) + e^{−(r/r_loc)²/2} (C1 + C2 (r/r_loc)²). With K = |G| in bohr⁻¹,
x = K r_loc, Ω = a³/4, and twice the Hartree value for Ry:

    V_G = (2/Ω) e^{−x²/2} [ −4πZ/K² + (2π)^{3/2} r_loc³ (C1 + C2 (3 − x²)) ],   G ≠ 0.      (1)

A test compares (1) with a numerical radial transform of V(r) **[tested]**. *Units by hand:* the Hartree potential of a density rho_G/Ω is
4π rho_G/(Ω K²) Ha, or 8π rho_G/(Ω u |G|²) Ry with u = (2π/a)² and |G| in units of 2π/a. That is kappa rho_G/|G|² with kappa = 8/(πa), the
constant of the 3D note. So V and V_rho are in the same units.

**G = 0.** The −Z/r tail, the electrons' Hartree term and the ions' repulsion each diverge at G = 0 and cancel in a neutral cell. We set V_0 = 0 and
rho_0 plays no part in D. Two constants are dropped, and neither depends on the state: the ion–ion (Ewald) energy, and what is left of V at G → 0, per
cell 2 · (2/Ω)[2πZ r_loc² + (2π)^{3/2} r_loc³ (C1 + 3C2)] = −0.000137 Ry. An energy to be compared with another code needs both added back.

**Lattice constant.** a = 7.4 bohr = 3.9159 Å, our choice. It is close to a = 3.915(2) Å for fcc ⁴He at 38.5 K and 0.493 GPa, a neutron
measurement of Thomlinson, Eckert and Shirane (1978) that we know only as quoted by Herrero (2008).

For a = 7.4: u = 0.720935 Ry, kappa = 0.344119, Ω = 101.306 bohr³, N = 1.

## 2. Proofs with an infinite potential

### Reduction to a finite potential [proven]

Let V^c be the part of V with |G| ≤ R, V^t the rest, and τ = sum_{|G|>R} |V_G|. Then

    |E_V(gamma) − E_{V^c}(gamma)| = 2 |∫ Tr(V^t gamma_k)| ≤ 2Nτ   for every state,   so   |E_inf(V) − E_inf(V^c)| ≤ 2Nτ.

*Proof.* V^t is a continuous function with |V^t(x)| ≤ τ, gamma_k ≥ 0 and ∫ Tr gamma_k = N. The two functionals have the same states, since V^t is
bounded, and an infimum moves by no more than the functional does. ∎

So an enclosure for V^c, widened by 2Nτ on each side, holds for V, and V^c is a finite sum: **every step of both notes applies to it as it
stands.** The price is 4Nτ of width. V_G decays like K² e^{−x²/2}, so the sum of the moduli converges.
Here C1 + 3C2 = −4.0169 < 0 and C2 > 0, so both terms of (1) are negative for every K > 0: V_G has no sign change.

**Tail bound [proven].** Let c = (√5/2)(2π/a), the covering radius of the reciprocal lattice, and

    f(s) = 2 e^{−s² r_loc²/2} [ 4πZ/s² + (2π)^{3/2} r_loc³ (|C1 + 3C2| + |C2| s² r_loc²) ].

If (R − 2c) r_loc ≥ √2, then

    sum_{|G|>R} |V_G|  ≤  (2π)^{−3} ∫_{|y|>R−c} f(|y| − c) dy  =  (1/2π²) ∫_{R−2c}^∞ (s + c)² f(s) ds.      (2)

*Proof.* By (1), |V_G| ≤ f(|G|)/Ω, with equality here because both terms of (1) have the same sign. f decreases for s r_loc ≥ √2: the first two terms always do, and X e^{−X/2} does for X = s² r_loc² ≥ 2.
For y in the Voronoi cell of G, |y| − c ≤ |G|, so |V_G| ≤ f(|y| − c)/Ω there, provided |y| − c ≥ √2/r_loc, which holds because |y| > R − c. The cells are
disjoint and have volume (2π)³/Ω. ∎

The checker sums up to |G| = 42.5 bohr⁻¹ directly and uses (2) beyond it, where it is 8.5e-12 Ry. The integral is a combination of Gaussians, error functions
and, because (s + c)²/s² contains 2c/s, an exponential integral: the integral of e^{−s² r_loc²/2}/s from L = R − 2c is ½ E_1(r_loc² L²/2), so that
part is c E_1(r_loc² L²/2). All of them are incomplete Gamma functions, which can be enclosed rigorously. **[estimate]**, energies in Ry, rounded to nearest, so these are not bounds (at R = 30 the sum is 1.10003e-5):

| R (bohr⁻¹) | 15 | 20 | 24 | 26 | 28 | **30** | 32 | 34 |
|---|---|---|---|---|---|---|---|---|
| sum \|V_G\| over \|G\| > R | 1.4 | 8.1e-2 | 3.9e-3 | 6.1e-4 | 8.9e-5 | **1.1e-5** | 9.9e-7 | 9.0e-8 |
| bound (2) | 3.5 | 3.0e-1 | 1.9e-2 | 3.7e-3 | 6.0e-4 | **8.4e-5** | 9.8e-6 | 9.7e-7 |
| relative form, t = 1 | 3.9e-2 | 2.1e-3 | 9.6e-5 | 1.5e-5 | 2.1e-6 | **2.5e-7** | 2.2e-8 | 1.9e-9 |

*Relative form.* As in (4)', V^t ≤ θ (D_k² + t) with θ² = L_k(0) sum_{|G|>R} |V_G|². It is about 40 times smaller, but has to be multiplied by the
kinetic energy plus t, and it buys only about 3 bohr⁻¹ in R. We do not use it.

### Where the notes used that V is a finite sum

| step | used it? | for V itself | for V^c |
|---|---|---|---|
| 3D note 1, density in L² | no | | |
| 3D note 2, identity and lower bound | V bounded; Tr(V gamma) a finite sum | holds: V is bounded and continuous, the sum converges absolutely | unchanged |
| 3D note 3, Schur count | norm ≤ s = sum\|W_G\|; W_PQ has finitely many nonzero columns | norm bound holds; the columns do not end, and need a term like that in (8) | unchanged, but wasteful: section 3 |
| 3D note 4, orbits | no | 48 operations here | |
| 3D note 5, trial energy | finite rational sum | trial density is finite, so the sum is finite, but V_G is a ball | same |
| k-grid note, (2)' | "V a finite sum" in section 1; H(k) has bounded W | holds for bounded real W | unchanged |
| (3)' as an inequality, all k from k = 0 | W real, bounded | holds | unchanged |
| (3)' as a count | 3D note step 3 for W/(1 − a) | needs the column tail | unchanged, once per a |
| (4)'–(9)', (11)'–(14)' | only a, b, M, t, c_w and the gap | hold | unchanged |

So no step fails, and with V^c the one extra term is 4Nτ. V_G is no longer rational: it contains π and exponentials, and its enclosure radii enter every
matrix.

What does have to change is the **cost** of step 3 and of the lower bound. The two bounds that follow are for N = 1. They replace step 3 at each k.

### At most one level below nu [proven]

Fix k. Let v be a unit vector (finitely many plane waves), c > 0 and nu a real number. From here on ū = ⟨v, H v⟩ is the Rayleigh quotient; u stays (2π/a)².

    H + c |v⟩⟨v| − nu ≥ 0   ⟹   ⟨y, H y⟩ ≥ nu |y|² for y ⊥ v   ⟹   lambda_2 ≥ nu.      (7)

*Proof.* The rank-one term vanishes on v^⊥. Every 2-dimensional subspace contains a unit vector orthogonal to v, so the min-max formula gives
lambda_2 ≥ nu. ∎

With nu = mu + g, g > 0 and ū ≤ mu − g, exactly one level lies below mu and none in (mu − g, mu + g): lambda_1 ≤ ū ≤ mu − g gives the "at least one". That is
the hypothesis of Lemma 1 of the k-grid note.

**The hypothesis of (7) in the full space.** Let T = D_k², with entries T_K = u|K|² for K ∈ k + Λ*. P is the set T_K ≤ E, with n elements, and Q the rest. Take 0 < a < 1 and b from (3)' with
aE − b − nu > 0. By (3)', H ≥ aT − b at every k, so on Q

    (H + c|v⟩⟨v| − nu)_QQ  ≥  aT − b − nu  =:  D  >  0,

a diagonal. With B = W_PQ + c v_P v_Q* the splitting of the 3D note, step 3, gives: the hypothesis of (7) holds if

    S = (H − nu)_PP + c v_P v_P* − B D⁻¹ B*  ≥  0.

B has thousands of columns that matter little. Split Q at some F ≥ E into Q_1 (E < T_K ≤ F) and Q_2 (T_K > F), so that the shell T_K = F belongs to Q_1 only;
aF − b − nu > 0 follows from F ≥ E. Then S ≥ S_1 − λ, with

    S_1 = (H − nu)_PP + c v_P v_P* − B_1 D_1⁻¹ B_1*,      λ = (w_2 + c |v_P| |v_{Q_2}|)² / (aF − b − nu),

    w_2² = n sum_G |W_G|² − ‖W_{P, P ∪ Q_1}‖_F².      (8)

*Proof.* D is diagonal, so B D⁻¹ B* is the sum of the two parts, and the second is at most ‖B_2‖²/(aF − b − nu). ‖B_2‖ ≤ ‖W_{P,Q_2}‖_F + c|v_P||v_{Q_2}|. Each row of W over the full
lattice has squared norm sum_G |W_G|², so w_2 = ‖W_{P,Q_2}‖_F. ∎

So S_1 − λ positive definite is enough, and that is a statement about one n×n matrix. Q does not use sum|W_G| = 28.6 Ry here, which would need E above it with room to
spare; (3)' takes its place, with b at most 5.1 Ry. The count of (3)' itself still uses it, at k = 0 only.

### A sharp lower bound on lambda_1 [proven]

Let v and ū be as above, r = Hv − ū v, let nu satisfy (7) and ū < nu, and let a, b satisfy (3)' with 0 < a < 1. For 0 ≤ σ ≤ 1 put

    A_K = σ (a T_K − b) + (1 − σ) nu − ū.

If A_K > 0 for all K, then

    lambda_1  ≥  l := ū − sum_K |r_K|² / A_K.      (6)

*Proof.* Let x = αv + y with y ⊥ v, |x| = 1, x in the form domain. r ⊥ v by the choice of ū, so ⟨v, H y⟩ = ⟨r, y⟩. On y both ⟨y, Hy⟩ ≥ nu|y|² and
⟨y, Hy⟩ ≥ ⟨y, (aT − b) y⟩ hold, hence also their average with weights 1 − σ and σ. With |α|² + |y|² = 1,

    ⟨x, Hx⟩ − ū  =  2 Re(ᾱ⟨r, y⟩) + ⟨y, (H − ū) y⟩  ≥  −2|α| |⟨r, y⟩| + ⟨y, A y⟩  ≥  −|α|² ⟨r, A⁻¹ r⟩  ≥  −⟨r, A⁻¹ r⟩,

because 2|α||⟨r, y⟩| ≤ |α|² ⟨r, A⁻¹r⟩ + ⟨y, A y⟩. ∎

σ = 0 is Temple's inequality, ū − |r|²/(nu − ū). The residual of a plane-wave vector sits at high |K|, where A_K is large, so σ > 0 gains a factor 40 to 110 here. r has finitely
many entries because V^c and rho are finite sums. It is a convolution, so its cost is about linear in the number of waves. A test checks (6) on random matrices **[tested]**.

So per k-point a checker needs: v and r by an exact convolution, one positive-definiteness proof for (8), and (6).

## 3. Cost [estimate]

**Energy against Ecut.** Self-consistent on the 2×2×2 grid, Ry:

| Ecut | waves at Γ | E per cell | occupied levels | next level | sum\|W_G\| |
|---|---|---|---|---|---|
| 20 | 169 | −1.0213762 | −0.3639 to −0.1125 | 0.6582 | 18.7 |
| 40 | 411 | −1.2523457 | −0.3808 to −0.1713 | 0.6534 | 25.3 |
| 80 | 1243 | −1.3783172 | −0.4034 to −0.1977 | 0.6511 | 28.4 |
| 120 | 2229 | −1.4092150 | −0.4076 to −0.2049 | 0.6506 | 28.6 |
| 160 | 3479 | −1.4181121 | −0.4092 to −0.2068 | 0.6504 | 28.6 |
| 200 | 4909 | −1.4210211 | −0.4096 to −0.2075 | 0.6504 | 28.6 |

So the energy still moves by 3e-3 Ry between 160 and 200 Ry. The reason to doubt was right: the core needs hundreds of Ry.

**Levels** (4×4×4 grid, 200 Ry): E = −1.420356, occupied −0.395 to −0.182, lowest empty level 0.647 (at L), gap 0.83 Ry. The occupied band is 0.21 Ry wide. That is not narrow, contrary
to what we expected, though it is a quarter of the gap. We ask for lambda_2 ≥ nu = 0.617, which leaves room for (8), so mu = 0.217 and g = 0.400. Rounded like this, mu − g = −0.183 lies below the top of
the band, −0.182, so ū ≤ mu − g fails there. The checker takes g slightly smaller (section 7).

**b(a)** from one Schur complement at k = 0, Ecut 120 (n = 2229), as (3)' needs it, and rounded up for use:

| a | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 |
|---|---|---|---|---|---|---|
| minus the lowest level of (1 − a)T + W at 300 Ry | 0.694 | 1.047 | 1.572 | 2.319 | 3.373 | 4.878 |
| from the Schur complement | 0.697 | 1.053 | 1.585 | 2.348 | 3.444 | 5.082 |
| used | 0.70 | 1.06 | 1.60 | 2.36 | 3.45 | 5.1 |

The largest |ζ| in Lemma 1 is 0.078 bohr⁻¹, at a = 0.35. **c_w** for t = 0.25, 0.5, 1, 2, 4, 8: 0.935, 0.744, 0.638, 0.550, 0.471, 0.400.

**The linear part against the cutoff of the trial vector.** Mean over the 2×2×2 grid:

| Ecut | waves | ⟨ū⟩ | ⟨ū − l⟩ from (6) | from Temple |
|---|---|---|---|---|
| 200 | 4824 | −0.23518258 | 5.1e-3 | 2.0e-1 |
| 300 | 8904 | −0.23587713 | 3.9e-4 | 2.2e-2 |
| 400 | 13720 | −0.23592867 | 3.6e-5 | 2.7e-3 |
| 500 | 19166 | −0.23593320 | 4.1e-6 | 3.8e-4 |
| **600** | 25092 | −0.23593371 | **5.7e-7** | 6.2e-5 |

**The same with the 3D note's step 3**, where Ecut is the size of the matrix. A Rayleigh quotient of S, so the true loss is at least this:

| Ecut | 60 | 100 | 150 | 200 | 250 | 300 | 400 |
|---|---|---|---|---|---|---|---|
| waves at Γ | 821 | 1687 | 3143 | 4909 | 6735 | 8873 | 13635 |
| ⟨lambda_1 − l⟩ with sum\|W_G\| on Q | 1.7e-2 | 2.6e-3 | 3.9e-4 | 7.3e-5 | 1.6e-5 | 3.7e-6 | 2.6e-7 |

It converges faster with Ecut than (6), but alpha²/2 = 284 ⟨ū − l⟩ by (9)', so 1e-3 needs about 1e-6: n ≈ 10,000, dense, at some 1000 k-points. That is a no-go by itself.

**The k-grid.** Orbits under the 48 operations; the last columns are the width (11)' for four values of ⟨ū − l⟩:

| m | orbits | 4A_f | 2B² | 4e-6 | 2e-6 | 1e-6 | 5e-7 |
|---|---|---|---|---|---|---|---|
| 24 | 413 | 1.0e-2 | 1.7 | | | | |
| 28 | 624 | 1.6e-3 | 4.8e-2 | 6.5e-2 | 6.0e-2 | 5.7e-2 | 5.5e-2 |
| 32 | 897 | 2.6e-4 | 1.6e-3 | 5.7e-3 | 4.4e-3 | 3.5e-3 | 3.0e-3 |
| 34 | 1059 | 1.1e-4 | 3.1e-4 | 2.7e-3 | 1.8e-3 | 1.3e-3 | 9.8e-4 |
| 35 | 1140 | 6.9e-5 | 1.4e-4 | 2.1e-3 | 1.3e-3 | 8.8e-4 | 6.3e-4 |
| **36** | **1240** | 4.5e-5 | 6.0e-5 | 1.8e-3 | 1.0e-3 | 6.5e-4 | **4.3e-4** |
| 38 | 1440 | 1.9e-5 | 1.2e-5 | 1.4e-3 | 7.6e-4 | 4.3e-4 | 2.5e-4 |
| 40 | 1661 | 8.0e-6 | 2.3e-6 | 1.3e-3 | 6.5e-4 | 3.5e-4 | 1.9e-4 |

The density part B falls by a factor of about 1.5 per unit of m, and B² by 2.3. Below m = 34 nothing works, and beyond 36 more k-points gain little.

**Where rho comes from.** |rho~ − rho| enters (11)' under the square, next to alpha + 2B = 0.029. For a total of 1e-3 it may be up to 0.013, a density term ½|rho~ − rho|² of 9e-5. Measured density
terms:

- rho iterated at 120, 200, 300 Ry against trial vectors at 600 Ry, same 4×4×4 grid: 9.0e-5, 1.8e-6, 4.0e-8.
- grid 4³ against 2³, 6³ against 4³, 8³ against 6³, at 80 Ry: 8.9e-4, 2.2e-6, 1.1e-6. This does not fall fast.

So rho from an 8×8×8 grid at 300 Ry should do. This section assumes a density term of 5e-6 against the 36×36×36 grid, |rho~ − rho| = 0.003, a guess from the second list. Section 7 has a computed number.

**Error split** at m = 36, trial vectors at 600 Ry, R = 30, without slack in g (section 7 has the corrected one):

| part | Ry |
|---|---|
| k-grid, 4A_f | 4.5e-5 |
| density, ½(\|rho~ − rho\| + alpha + 2B)² with 0.003, 0.018, 0.011 | 5.2e-4 |
| of this, trial vectors alone, alpha²/2 | 1.6e-4 |
| linear, 2⟨ū − l⟩ | 1.1e-6 |
| tail of V, 4τ, rounded up | 4.41e-5 |
| **width** | **6e-4** |

For comparison, the energy itself moves by 2e-4 Ry between the 6³ and the 8³ grid at 80 Ry, so the k-grid error that is being bounded is real.

**Time per k-point, rehearsal without enclosures.** `estimate.py kpoint 36 5` does the work of a checker at L and four random points of the 36³ grid: trial vector at 600 Ry rounded to integers, its residual and density by exact convolution
(Kronecker substitution, `fmpz_poly`), (6), and (8) with E = 30 Ry, F = 300 Ry, c = 2, all matrix products exact.

| | at L | the four others |
|---|---|---|
| ū − l from (6) | 5.6e-7 | 4.5e-7 to 6.3e-7 |
| n in (8) | 272 | 276 to 289 |
| plane waves in Q_1 | 8578 | similar |
| margin of S_1 − λ | 0.030 | 0.10 to 0.25 |
| λ | 5.4e-4 | similar |
| CPU s: solve / residual / density / count | 1.9 / 1.0 / 0.6 / 1.9 | |
| CPU s, all | 5.4 | 5.3 to 5.7 |

An earlier run took 4.2 to 5.4 s. 1240 × 5.5 s = **1.9 CPU-hours**. The counts for (3)', one for each of up to six values of a at n = 2229, add minutes.

**Storage.** rho is one number for each of the 1207 orbits of G with |G| ≤ 30 bohr⁻¹, about 20 kB. The trial vectors and the Cholesky factors are recomputed by the checker, since nothing depends on how they were
found. Listing the trial vectors would take hundreds of MB.

## 4. Positive definiteness without trusting a factorisation

**Bound [proven].** Let A be the true real symmetric matrix, Â a rational approximation with |A − Â| ≤ Δ entrywise, L any rational matrix, s real, and R = Â − sI − L Lᵀ. L Lᵀ ≥ 0 whatever L is, so for symmetric Â

    lambda_min(A)  ≥  s − ‖R‖_∞ − ‖Δ‖_∞.      (9)

*Proof.* A = sI + L Lᵀ + X with X = R + (A − Â). X = A − sI − L Lᵀ is symmetric, so its spectral norm is at most its largest row sum of moduli, and that is at most
‖R‖_∞ + ‖Δ‖_∞. The row sums are taken of X as a whole: if Â is not symmetric, neither are R and A − Â, and the bound on the spectral norm does not hold for each of
them by itself. ∎

L is a float Cholesky factor of Â − sI rounded to multiples of 2^−bits. The product L Lᵀ and R are computed in integers.

**In the full space.** Use (9) for A = S_1 of (8). If the right side of (9) is at least λ, then S ≥ S_1 − λ ≥ 0, the hypothesis of (7) holds, and there is at most one level below nu. The trial energy gives at least one. For
(3)' the 3D note's S for W/(1 − a) is used in the same way: no eigenvalue below −b/(1 − a) is plain positive definiteness, with no trial vector.

**Two exact products.** `fmpz_mat` trusts only python-flint. The other splits the integers into halves of 15 bits and multiplies them as doubles with BLAS; all partial sums are integers below 2⁵³, so it is exact **if** the BLAS does
nothing but multiply and add IEEE doubles, in any order. A Strassen-type BLAS would break that argument. Both give the same residual **[tested]**.

**Measured** for matrices built from this V, with least eigenvalue 0.05 above s. CPU seconds include the conversions between numpy and flint:

| n | bits | ‖R‖_∞ | `fmpz_mat` | split BLAS |
|---|---|---|---|---|
| 300 | 30 | 3.3e-7 | 0.2 s | 0.0 s |
| 1000 | 30 | 1.6e-6 | 1.4 s | 0.2 s |
| 1000 | 40 | 1.5e-9 | 1.9 s | |
| 2000 | 30 | 3.9e-6 | 8.1 s | 1.3 s |
| 2229 | 30 | 4.5e-6 | 11.4 s | 1.6 s |

An earlier version of the script gave peak memory: 0.24 GB at n = 1000, 0.71 GB at n = 2000 with 30 bits, 1.2 GB with 40 bits, and 40 s in all for n = 2000 with 40 bits. **We did not measure n = 4000**: no matrix
here is that large, and our conversion through Python integers would come near the 4 GB we may use.

**The rounding term is negligible.** At n ≈ 300 and 30 bits it is 3e-7 against a spectral margin of 0.03, and ‖R‖ is proportional to 2^−bits, so 20 bits would do. For (3)' it is 4.5e-6 against at least
1e-3 of room in the b we use. `fmpz_mat` is fast enough, so nothing needs the BLAS assumption.

**Rump's a priori bound** (2006) shows positive definiteness from the mere success of a float Cholesky factorisation, with a shift of the order of n · 1.1e-16 · trace. For n = 290 that is about 2e-10, much smaller than ‖R‖, and it saves the
product. It needs a rounding model for the BLAS and LAPACK in use. We quote its form from memory and did not read the paper. As the exact product costs 0.2 s, there is no reason to take it.

## 5. Verdict [estimate]

**Go**, for helium at a = 7.4 bohr:

| | bar | estimate |
|---|---|---|
| width, Ry per cell, rounded up | 1e-3 | 5.7e-4; 5.6e-4 to 6.0e-4 |
| CPU-hours to check | 4 | 2.1; 1.6 to 3.0 if every k-point took as long as the fastest or the slowest of 18 |
| certificate | 5 MB | 0.03 MB |

with m = 36 (1240 orbits), trial vectors at 600 Ry (25,000 waves), matrices of n ≈ 290. The terms are in section 8. Since helium passes, we did not look at a compressed cell or at another potential, and nothing here says how those would do.

(10)' was not computed for helium. If it gains the factor 8 in alpha² it gave for the other crystals, a lower cutoff for the trial vectors would do.

**Least certain:**

1. **The time.** It is measured with enclosures, but at 18 of 1240 orbits and on a machine shared with other jobs. The mean of one trial was 5.9 CPU s and that of another, under more load, 7.3.
2. **The steepness in m.** B² changes by 2.3 per unit of m, so a few percent in |ζ| decide between m = 36 and 38 or 40. At m = 40 it would be 3.1 CPU-hours at the mean time per k-point.
3. **|rho~ − rho| against the 36³ grid** is a guess from the last change of rho, on the 24³ grid (section 8). The full run computes it.
4. **c_w and the band edges.** The table has c_w at k = 0 with its tail as a plain integral, and the band edges from the 4×4×4 grid. A side check, not in the script, at every 12th orbit of the 36³ grid and the points of high symmetry
   found c_w largest at k = 0 up to 1e-4, no occupied level above the one at (1, ½, 0), and no second level below the one at L. The other orbits were not looked at. The checker of section 8 has c_w with its tail enclosed, and at the orbits it ran the largest is at k = 0 too.
5. **The proofs of (1), (2), (6) to (9)** have been read once, by a separate model (see the top); no error was found in the bounds. That is not a formal proof, and
   sections 3, 7 and 8, the older notes and the code were not part of it. Nobody but us has read the proofs of sections 7 and 8.
6. The checker of section 8 ran at 18 of the 1240 orbits. The margin was smallest, 0.0406u = 0.029 Ry, at L, where the second level is lowest. One orbit without margin, or with a level above U, would make the full run end in UNKNOWN.
7. (3)' is proven for a = 0.35 and 0.65 only. The k-grid part of the table in section 3 uses up to six values of a, the others with float estimates of b. The checker uses only 0.35 there.

**Not covered:** exchange and correlation, nonlocal parts (which almost all other elements in these tables have), N > 1 for (6) and (8), anything about real helium.

## 6. What we read

- Hartwigsen, Goedecker and Hutter (1998), Phys. Rev. B 58, 3641, [arXiv cond-mat/9803286v1](https://arxiv.org/abs/cond-mat/9803286): the form of the potential and table I, as extracted text.
- Goedecker, Teter and Hutter (1996), Phys. Rev. B 54, 1703, [arXiv mtrl-th/9512004v1](https://arxiv.org/abs/mtrl-th/9512004): the form of the potential and its tables 5 and 6, as extracted text.
- CP2K, [`data/GTH_POTENTIALS`](https://raw.githubusercontent.com/cp2k/cp2k/master/data/GTH_POTENTIALS), master branch, header "Last update (02.04.2024, MK)", accessed 2026-12-28: the helium entry.
- Herrero (2008), [arXiv 0804.0538v1](https://arxiv.org/abs/0804.0538): only the passage that quotes the lattice constant of Thomlinson, Eckert and Shirane (1978), Phys. Rev. B 18, 1120. We did not read the 1978 paper.
- Rump (2006), "Verification of positive definiteness": **not read.**

In this repository: rhf-3d.md, rhf-kgrid-3d.md, dft-scoping.md, `experiments/rhf3/check.py`, `experiments/rhf1k/estimate3d.py`. We did not search the literature for earlier certified energies with a published pseudopotential, so we say nothing
about precedent. (6) is a weighted form of Temple's inequality and (7) a standard rank-one argument; we claim neither as ours.

## 7. A checker for one k-point

[`kpoint.py`](../experiments/rhfpsp/kpoint.py) proves the per-k-point part of the certificate with enclosures, for the trial density in
[`rho.json`](../experiments/rhfpsp/rho.json) (floats, rounded). **The numbers in this section are for the first `rho.json`, from the 8³ grid at 300 Ry, and U = −0.180.**
Section 8 has a better rho and U = −0.179. For a rational k it returns, or fails: lambda_1 ∈ [l, ū]; at most one level below nu;
ū ≤ U; and the density of the trial state. It **assumes** (3)' for the pairs (a, b) it is given. The same code proved (3)' for the two pairs used, so for these k-points
nothing is left assumed. All of it is about V^c with that density. It trusts Python integers, python-flint (balls and exact products) and numpy's integer arrays,
and no result of BLAS, LAPACK or scipy.

**Hypotheses.** k = j/m with Python integers j and m > 0; a > 0, r_loc > 0, Z ≥ 0 (the bound (2) for the tail needs the signs). The checker tests these. Parameters are exact: a string, an integer or a fraction means itself, and a float
means its exact binary value.

### The steps that keep the arithmetic exact [proven]

All energies are divided by u, so |K|² is rational for rational k. H/u = |K|² + W/u.

**A rational operator.** Let w_G be a multiple of 2^−44 near W_G/u, with w_G equal on each orbit of the 48 operations, H_rat = |K|² + w, and

    δ = sum_G |W_G/u − w_G|,   rounded up from balls that contain the errors of V_G, kappa and u.

*Then |H/u − H_rat| ≤ δ in the full space at every k*, because the difference is multiplication by a function of modulus at most δ. So:

- (7): if H_rat has at most one level below nu/u + δ, then H/u has at most one below nu/u, by the min-max formula.
- (3)' for H gives (1 − a)|K|² + w ≥ −(b/u + δ). So b/u + δ takes the place of b/u in D, in A_K and in λ, and with nu/u + δ the diagonal D loses 2δ.
- (6) for H_rat gives l_rat ≤ lambda_1(H_rat), so lambda_1(H)/u ≥ l_rat − δ. The true quotient is at most the one of H_rat plus δ.
- In the energy, replacing V would cost 4N · uδ of width, by the argument for the tail. The checker of section 8 does not replace it there, so it has no such term.

This holds for any integers 2^44 w_G. There must be exactly one per orbit, converted once, because δ, the matrix, w_2 and sum|w_G| all have to describe the same operator.

Every matrix below is exact, so Δ = 0 in (9).

**Rounding B.** B holds the rows of P, for the columns of P and Q_1, and is rounded to multiples of 2^−28. In the full space this adds the symmetric operator [[E_1, E_2], [E_2ᵀ, 0]] with E_1 the P–P block. Its norm
is at most its Frobenius norm,

    ε = (|E_1|_F² + 2|E_2|_F²)^{1/2}.

It is not in general at most |[E_1 E_2]|_F: for E_1 = E_2 = 1 it is 1.618 against 1.414 **[tested]**. The rounded operator minus (nu/u + δ + ε) ≥ 0 implies the claim for H_rat, so ε is added to nu before the Schur
complement, and D contains it. After that S_1 is computed exactly, except that its diagonal is rounded down, which only makes it smaller. D^{−1} is replaced by w²/4^16 with integers w. The inequality w²D ≥ 4^16
is checked exactly, so w²/4^16 ≥ D^{−1}, and S_1 only gets smaller. The w come from floats, and 0 < w < 2^24 is checked before they become 64-bit integers.

**No clipping.** w_2² = n sum_G w_G² − ‖W_{P,P∪Q_1}‖_F² and |v_{Q_2}|² = |v|² − |v_{P∪Q_1}|² are differences of integers. A negative one means that the matrix and the list disagree, and the checker fails.

**A rounded quotient, and v not normalised.** Let v ≠ 0 be an integer vector, u' any real number, and r' = H_rat v − u'v. For y ⊥ v, ⟨v, H_rat y⟩ = ⟨r', y⟩, since u'⟨v, y⟩ = 0. That is all the proof of (6) uses about r. With v/|v| for the
unit vector, l = ū − |v|^{−2} sum_K |r'_K|²/A_K. The checker keeps ū exact in "ū − ..." and puts an upper bound of ū into A_K, which makes A_K smaller. The v in (6) and in (7) is the same integer vector. (A u' far from ū would cost
width, not correctness.)

**A_K > 0 for all K.** A_K = σa|K|² + const grows with |K|², so its sign at the smallest |K|² decides. The covering radius of the lattice has square 5/4, so the smallest |K|² is in the complete list of all waves with |K|² ≤ 3.

**Complete lists.** Q_1 must hold every wave with E < |K|² ≤ F. The list comes from the integers m²|K|². It must have no repetition, only lattice vectors, the right |K|², and as many elements as a second count that lists nothing: for each x and y it counts
the z in an interval found with integer square roots.

**(9)** is applied to an exactly symmetric integer matrix; the symmetry is tested.

**64-bit integers.** Arrays in numpy's int64 are used only where a bound that is checked first excludes an overflow: |x_K| ≤ 2^30 in v, |B| < 2^32 with w < 2^24, m²|K|² < 2^62 in a list of waves
(for the trial vector even 3m²|K|² < 2^62, so |G|² ≤ 4 max |K|² in its density fits too). The bounds are checked from both sides, since −2^63 is its own absolute value in 64 bits. The sums of squares and products behind ū, r', w_2 and the density are formed in Python integers, or from halves of 24 bits. So is m²|K|² for r'.

**The convolution is exact.** `convolve` in [`estimate.py`](../experiments/rhfpsp/estimate.py) forms sum x_G y_{G'} over G + G' = H. Let h_1 and h_2 bound the primitive coordinates n of the two lists, and N = 2(h_1 + h_2) + 1.
The vector n goes to the exponent ((n_1 + h_i)N + n_2 + h_i)N + n_3 + h_i. In a sum of two exponents each digit is between 0 and 2(h_1 + h_2) = N − 1, so nothing is carried, and the exponent determines the three digits, hence n + n'.
The coefficient of the product of the two integer polynomials at that exponent is therefore the sum we want. FLINT multiplies integer polynomials exactly. The code needs three things for this:

- The vectors in each list are distinct, since a repeated one would overwrite the first. They come from the checked lists of waves.
- The primitive coordinates are integers. Only lattice vectors pass the check of the lists.
- The values fit into int64, in which the two tables are filled before they become Python integers. Those of v are at most 2^30 and those of w below 2^48.

A comparison with a dictionary sum over two full boxes, with negative numbers, ±2^63 (less one on the positive side) at the corners and all three digits at their extremes at once, agrees **[tested]**. The checker also compares the sum of all coefficients with the product of the two sums.

**The tail.** With s = |y| − c the integral in (2) is a sum of moments ∫_L^∞ sⁿ e^{−s²r_loc²/2} ds = ½ (2/r_loc²)^{(n+1)/2} Γ((n+1)/2, r_loc²L²/2), n = −2, ..., 4, and arb encloses the incomplete Gamma function. n = −1 is the exponential integral.

**The density.** rho~_G = 2 sum_K v_{K+G} v_K/|v|² is a ratio of integers, averaged over each orbit of the 48 operations and rounded to multiples of 2^−60, so with an error of at most 2^−61. The part beyond |G| = 30 bohr⁻¹ is an exact finite
sum too, and enters (11)' through its dual norm, which is returned as an upper bound. Averaging over the operations does not increase that norm.

**(3)' at k = 0.** The Schur argument of (8) without v, for (1 − a)|K|² + w + b/u − δ, with sum|w_G| as the bound for w on Q.

**Printed numbers.** A printed bound is the exact end of the ball rounded outward in decimal: l and margins down, ū, widths and error terms up. The times, the memory and the largest radius are diagnostics.

### A second reading

An independent reading by another language model (Codex), from the note and the code only, went through this section and `kpoint.py`. It did not run the checker; it had neither numpy nor python-flint. It took (1), (2) and (6) to (9) as given and derived the reductions above again. It found no
error in them. It did find inputs for which the code accepted a false statement, or could have. We ran its examples on the code, all of them reproduced, and we repaired:

- m²|K|² in the residual was computed in 64 bits. With m = 3·10^8 it wrapped, and the checker returned l = +1.7e-5 Ry for an operator with lambda_1 ≤ 0.
- A weight w above 2^63 became −2^63 in the cast to integers, and a shell of Q_1 dropped out. A nu above two levels passed.
- Options meant for tests could replace the matrix, or the pair (a, b) in (6), and give a false count or a false l. The matrix can no longer be passed, and (a, b) must be one of the given pairs. A list of waves with |K|² beyond 64 bits passed its check.
- A list of w_G with a half-integer was used in two different ways, and the ball for ū missed the quotient.
- The bounds used an absolute value that leaves −2^63 negative, the hypotheses on k, a, r_loc and Z were not checked, and the printed ends of an interval were rounded to nearest, which can put both on one side of lambda_1.

None of this touches the runs reported below. We printed the largest integers of the 12 k-points **[checked]**: |B| ≤ 5.7·10^8, with 2^32 = 4.3·10^9 allowed; w ≤ 14,886, with 2^24 = 1.7·10^7 allowed; |B w| ≤ 6.5·10^11 and
m²|K|² ≤ 5,335,587 in the residual, both far below 2^63 = 9.2·10^18. For the two counts at k = 0 we did not print them; they pass the same checks of B and w.

After the repairs we ran the 12 k-points and both counts for (3)' again, and all pass. At L, rounding outward gives the same nine digits as before. In the tables below, some bounds changed in the last digit, because they had been rounded to nearest.

### Slack in g

We fix U = −0.180 Ry first, have ū ≤ U checked at every k, and set mu = (nu + U)/2 = 0.2185, g = (nu − U)/2 = 0.3985. The highest ū found is −0.180163, at (1, ½, 0), so the slack is 1.6e-4 Ry. That is much more than the errors of ū (δ and rounding, 5e-10); it
is there for k-points that we have not looked at. **[estimate]** at m = 36, energies in Ry:

| | no slack, U = −0.1819 | U = −0.180 | U = −0.175 |
|---|---|---|---|
| mu, g | 0.21755, 0.39945 | **0.21850, 0.39850** | 0.22100, 0.39600 |
| k-grid, 4A_f | 4.51e-5 | **4.68e-5** | 5.16e-5 |
| alpha, 2B | 0.01798, 0.01103 | **0.01802, 0.01144** | 0.01812, 0.01261 |
| width with \|rho~ − rho\| = 0.003, the old guess | 6.03e-4 | **6.19e-4** | 6.66e-4 |
| width with \|rho~ − rho\| = 0.0015, from below | 5.56e-4 | **5.71e-4** | 6.16e-4 |

The slack costs 1.6e-5 Ry, or 3%, and m stays 36. Without slack the claim ū ≤ mu − g would be false: the top of the band is −0.1802 at 600 Ry, not −0.1819 as at 200 Ry. With the corrected numbers m = 35 gives 7.9e-4 and m = 37 gives 4.4e-4 (for 0.0015).

### |rho~ − rho| [estimate]

One step from `rho.json` at 300 Ry: the lowest states for its potential on a k-grid, their density, and the dual norm of the difference up to |G| = 30 bohr⁻¹. Floats.

| grid | orbits | \|rho~ − rho\| | against the grid before |
|---|---|---|---|
| 8³, the grid of `rho.json` | 29 | 4.3e-5 | |
| 12³ | 72 | 8.14e-4 | 8.15e-4 |
| 16³ | 145 | 1.10e-3 | 2.85e-4 |

The last change is 2.9 times smaller than the one before. **If** that ratio persists, the finer grids add 1.5e-4, so about 1.25e-3 at 36³. By the list in section 3, a density iterated at 300 Ry is also about 2.8e-4
from the one of trial vectors at 600 Ry. We use the sum, 1.5e-3, half the old guess of 3e-3. It is a float number for one step at 300 Ry with an extrapolation in the grid, not a bound, and nothing was run at 36³.
Section 8 has a `rho.json` from a finer grid.

### Measured

**Proved [checked]** at 12 orbits of the 36³ grid: L, Γ, (1, ½, 0) and nine drawn at random. All pass with nu = 0.617, U = −0.180, c = 3, E = 42u = 30.3 Ry and F = 416u = 300 Ry. For example, lambda_1 at L lies in [−0.229759827, −0.229759259] Ry.

| k | ū − l, with 2δ | margin of (8) | CPU s |
|---|---|---|---|
| L | 5.7e-7 | 0.029 | 5.4 |
| Γ | 3.6e-7 | 0.20 | 6.8 |
| (1, ½, 0) | 6.3e-7 | 0.36 | 6.5 |
| nine random orbits | 4.0e-7 to 6.4e-7 | 0.082 to 0.20 | 5.7 to 10.2 |

**CPU seconds per k-point**, 12 points, one process with 2 BLAS threads:

| | solve | residual | density | positivity | all |
|---|---|---|---|---|---|
| median | 2.2 | 1.2 | 0.7 | 1.9 | 6.2 |
| mean | 2.6 | 1.4 | 0.7 | 2.1 | **6.75** |
| range | 1.7 to 4.4 | 1.2 to 2.0 | 0.5 to 0.9 | 1.7 to 2.8 | 5.4 to 10.2 |

The rehearsal had 5.5 s. At L, the one point we ran twice, the checker took 5.2 and 5.4 s, so the enclosures themselves cost next to nothing. Other jobs were running on the same 4 processors (load about 7), which raises CPU times; we did not
separate that from the differences between k-points. The run after the repairs took 5.5 to 7.5 s, 6.10 on average, so the added checks cost nothing visible; we keep the older times in the tables, which the extrapolation uses. The two counts below
took 112 and 118 s this time. Peak memory: 0.29 GB. The enclosures of all V_G, once: 0.5 s.

**Extrapolated** to 1240 orbits **[estimate]**: 2.3 CPU-hours at the mean, 1.9 if every point were as fast as the fastest, 3.5 if as slow as the slowest. Six counts for (3)' add 0.16.

**(3)' [checked]** at k = 0 with n = 2229 (E = 166u, F = 624u, 14,132 waves in Q_1):

| a | b, Ry | margin | λ | CPU s | peak memory |
|---|---|---|---|---|---|
| 0.35 | 1.60 | 0.022 | 4.1e-3 | 98 | 2.4 GB |
| 0.65 | 5.1 | 0.030 | 8.1e-3 | 96 | 2.4 GB |

**Every new error term**, in Ry:

| term | size | added to | to compare with |
|---|---|---|---|
| largest radius of W_G/u (no unit) | 3.0e-38 | δ | |
| δ, times u | 4.6e-10 | nu, b, l, ū | ū − l = 3.6e-7 to 6.4e-7 |
| 4N · uδ | 1.9e-9 | width of the energy | 6e-4 |
| tail τ; of this, (2) beyond 42.5 bohr⁻¹ | 1.11e-5; 8.5e-12 | 4Nτ = 4.5e-5 of width | 6e-4 |
| λ | 5.3e-4 to 6.0e-4 | S_1 | margin 0.029, after all three |
| ε, rounding of B | 3.1e-6 | nu | the same |
| ‖R‖_∞ of (9) | 2.6e-7 | S_1 | the same |
| density beyond 30 bohr⁻¹, dual norm | 1.1e-6 to 1.7e-6 | \|rho~ − rho\| | 1.5e-3 |
| rounding of the density | 2^−61 per coefficient | rho~_G | |

**False claims are rejected** **[tested]** in [`test_rhfpsp_kpoint.py`](../tests/test_rhfpsp_kpoint.py): nu above lambda_2, a b that leaves D or A_K not positive, a false b in the count for (3)', a wrong density, a claimed l that a perturbed trial vector does not support, too much of the
second level in v, U below ū, a wave missing from Q_1 or listed twice, one changed w_G, a coefficient changed on one side only (so that the matrix is not symmetric), and each input of the second reading. Most of these run on a small model with the potential cut at |G|² = 48, where all levels are known from a full diagonalisation. The counts at n = 2229 take
minutes and are not in the test suite.


## 8. The checker for the energy per cell

[`check.py`](../experiments/rhfpsp/check.py) turns a certificate into an enclosure of E_inf for V itself, tail and k-grid error included, or prints UNKNOWN. [`make.py`](../experiments/rhfpsp/make.py)
writes the certificate; nothing in it is trusted. **The full run over 1240 orbits has not been made, so there is no enclosure for helium here.** The file [`helium-36.json`](../experiments/rhfpsp/certificates/helium-36.json)
is marked as a draft and claims no energy. What has run: (3)' and 18 orbits for helium, and the whole program on a small model.

**The certificate** holds the model, rho, m, nu, U, the pairs (a, b), the constants (a, eta, t, rel) of the three estimates and the cutoffs: 34 kB. It does not hold the trial vectors. The checker finds them itself with a float
eigensolver that is not trusted, and proves what it needs about the vector that comes back.

### The sum, with every sign [proven]

All levels are those of H(k) = D_k² + V^c + V_rho with the rho of the certificate. ⟨ ⟩ is the mean over the grid: orbits with their sizes as weights. N = 1.

    2⟨l⟩ − 2A_f − ½D(rho, rho) − 2τ   ≤   E_inf(V)   ≤   2⟨ū⟩ + 2A_f − ½D(rho, rho) + ½(|rho~ − rho| + alpha + 2B)² + 2τ.      (10)

| term | from | lower side | upper side | in the width |
|---|---|---|---|---|
| sum of the levels | (6) and the quotient, both rounded outwards by δ | +2⟨l⟩ | +2⟨ū⟩ | 2⟨ū − l⟩ |
| k-grid error of that sum | (7)' | −2A_f | +2A_f | 4A_f |
| Hartree energy counted twice | exact sum over rho, times kappa | −½D | −½D | 0 |
| density: rho is not the density of the ground state | (2)' | 0, as D ≥ 0 | +½(...)² | ½(...)² |
| of this, trial density against rho | near part, rounding, part beyond 30 bohr⁻¹ | | \|rho~ − rho\| | |
| trial vectors against the true states | (9)' | | alpha | |
| k-grid error of the density | (8)' | | 2B | |
| tail of V | section 2 | −2τ | +2τ | 4τ |

- *Why this is (11)' plus the tail.* (11)' holds for V^c, and |E_inf(V) − E_inf(V^c)| ≤ 2Nτ.
- *Where δ went.* It is not a separate term. l and ū are already bounds for the levels with the true V^c and the true V_rho, and D is computed with a ball for kappa. The 4N · uδ in the table of section 7 would be for a checker that replaces V.
- *|rho~ − rho|* ≤ (norm of the averaged coefficients minus rho, exact rationals up to |G| = 30 bohr⁻¹) + (norm of 2^−61 in every coefficient) + ⟨norm of the part beyond⟩. The last is a mean of norms, so at least the norm of the mean.

### Why the constants of the k-grid note hold here [proven]

`strip_sum` (A_f, and B without c_w/rel), `shell_sum` (14)' and `c_w_squared` (13)' with (12)' are imported from `experiments/rhf3k/check.py` without change. What they need, and why it is true here:

| hypothesis | here |
|---|---|
| W real, bounded, a finite sum | V^c + V_rho: coefficients for \|G\| ≤ 30 bohr⁻¹ only, real, and equal on ±G. The size or number of coefficients enters none of these constants |
| units: Λ* the integer triples all even or all odd, energies unit · \|K\|² | the same, unit = u = (2π/a)² as a ball. b, mu, g, t are in Ry, and `kinetic` divides by the same u |
| kernel of D is kappa/\|G\|² | the same, kappa = 8/(πa) |
| N | 1, passed on explicitly |
| exactly N levels below mu, none in (mu − g, mu + g), at every grid point | at each orbit at most one level below nu and ū ≤ U. With mu = (nu + U)/2 and g = (nu − U)/2 these are mu + g and mu − g. The other points of the orbit have the same levels |
| (3)' at k = 0 for each (a, b) in use | `kinetic`, with the same rho. A certificate whose constants use an a that is not in its list is refused |
| one k per orbit | the proof in the k-grid note uses of a symmetry only that it is orthogonal, maps Λ* to itself and leaves V and rho unchanged. This holds for all 48 operations of the cube: V_G depends on \|G\| only, and rho is given per orbit. That note had 12 because its crystals have fewer |
| (12)': r > 2c + \|G\| | r = 20 and \|G\| ≤ 2, so s ≥ 15.7. The function raises an exception if s ≤ 0; with the fixed r this cannot happen |

*r = 20 instead of 14.* The k-grid checker adds up to |K| = 14 and gives the rest to (12)'. At Γ this gives c_w = 0.670 at t = 1; r = 20 gives 0.651 and r = 26 gives 0.646. The tests of the helium checker use r = 7, for speed, which gives 0.905. alpha and B are proportional to c_w. r = 20 costs 0.5 CPU s per k-point.

*c_w at every orbit.* (8)' and (9)' need c_w at the grid points, so the checker computes it at one k of each orbit and takes the largest. That is less than a tenth of the time per k-point, so we did not look for one bound for all k.

**The list of orbits.** The images of each listed k under the 48 operations are written in integer coordinates modulo m and marked. The checker fails if an orbit has not the stated size, if a point is marked twice, or if one of the m³ points is left.

### Results are kept in a log

The k-points go one by one, as exact fractions, into an append-only file with one line each. A killed run goes on from there; a line that was cut off is dropped. Each line carries a hash of the model, rho, m, every parameter and the source files of the checker, and a
second one of the line itself. A line that does not match is computed again. The hash does not say that a line makes sense, so every value is checked before it is used: l, ū, the margin, the norm beyond the cutoff and
c_w² must be exact fractions written as text, with l ≤ ū, no negative margin or norm and c_w² > 0; the density must be a list of integers of the right length and size. Otherwise the result is UNKNOWN. The claimed energies are not in the hash, so they can be put in after the run. **The final sum trusts this file**: hash and seal find accidents, not
forgery. Of the program the hash covers the source files only: not the versions of Python and of the libraries, which each line notes and the report prints but nothing compares; not compiled files (.pyc) that do not match their sources; not changes in memory. `src/chemcert/outward.py`, which `rhf3/check.py` loads for its own printing, is not in it either; the helium checker does not use it.

`--recompute` starts without the old log. It locks it, so the log of a run in progress stays where it is, renames it to LOG.old and creates the new one only if no file of that name exists. Otherwise it stops. The two worker processes load the source files anew; if these have changed since the run began, nothing more goes into the log.

What the program prints as a bound is rounded outward from exact numbers: the width, its terms and c_w up, the margins and 2⟨l⟩ down. Times and memory are rounded to nearest.

The conditions on which soundness depends raise an exception and are not `assert`s, which `python -O` drops, in `kpoint.py` and the older checkers it imports as well. One `assert` is left in the hashed files, in `split_product` of `estimate.py`; it belongs to a float estimate that the checker does not call.

**Second reading.** This section and `check.py` have had a second reading. It found that `--recompute` could use old results: if LOG and LOG.old were two names of one file, the rename did nothing. This is repaired. The reader had no numpy and no python-flint and did not run the real program, so the numbers here have not been reproduced by that reading.

### U, and the pairs (a, b)

**U = −0.179 Ry, not −0.180.** The new rho moves the top of the band at (1, ½, 0) from −0.18016 to −0.17967 Ry, so ū ≤ −0.180 is false and the full run would have ended in UNKNOWN. The slack is now 6.7e-4 Ry. mu = 0.219, g = 0.398.

**Two pairs: a = 0.35, b = 1.60 and a = 0.65, b = 5.1.** A_f, B and alpha use only the first; in floats no other single a is better at m = 36, and the best mixture of six gains 1% of the width **[estimate]**. The second is for (8). We first left it out, and every orbit
we tried passed, but with little room between Γ and L:

| k | margin of (8), first pair only | both pairs |
|---|---|---|
| Γ | 0.032u | 0.28u |
| (5/18, 5/18, 5/18) | 0.017u | 0.16u |
| (⅓, ⅓, ⅓) | 0.017u | 0.11u |
| L | 0.039u | 0.040u |

With one pair the smallest margin of the 37 orbits tried was at (⅓, ⅓, ⅓) and it did not vary smoothly with k. With both it is at L, where the second level is lowest. The pair costs about 100 CPU s once.

**Both pairs are proven with the new rho [checked]**, as (3)' at k = 0 with n = 2229, one after the other:

| a | b, Ry | margin | CPU s | peak memory |
|---|---|---|---|---|
| 0.35 | 1.60 | 0.0326u = 0.0235 Ry | 96 | 2.4 GB |
| 0.65 | 5.1 | 0.0436u = 0.0314 Ry | 100 | 2.5 GB |

### A better rho

The old `rho.json` came from the 8³ grid at 300 Ry. One step from it at 600 Ry on the 16³ grid, then one step from the result on the 24³ grid. Floats **[estimate]**:

| step | orbits | \|rho~ − rho\|, new against the one before | CPU min |
|---|---|---|---|
| 16³, 600 Ry | 145 | 1.19e-3 | 10 |
| 24³, 600 Ry | 413 | 5.75e-4 | 26 |

That is 36 CPU minutes in all, a little more than the 30 we had set. The last change is larger than the 1.5e-4 that section 7 extrapolates from the grids alone, because an error in rho is not gone after one step: a step passes on about 0.32 of it (measured on the 8³ grid
at 300 Ry), here 0.32 · 1.19e-3 = 3.8e-4. Against the 36³ grid we therefore expect about 0.32 · 5.75e-4 = 1.8e-4 plus the change of the grid from 24³ to 36³. We did not run that grid and use **6e-4**, the whole last change, as a cautious guess.

*Effect on the width:* with everything else fixed, |rho~ − rho| from 1.5e-3 to 6e-4 takes 2.8e-5 Ry off, from 5.94e-4 to 5.66e-4. The higher U that this rho needs costs 1.6e-5 of it. So the gain is small, about 2%: alpha + 2B = 0.030 dominates.

### Measured

**Per k-point**, at 18 orbits of the 36³ grid, all **[checked]**: at most one level below nu, ū ≤ U, l and ū, density. One process, everything included. c_w is given at t = 1.5 and t = 1. Bounds are rounded outward: ū − l and c_w up, the margin down. The table is from the present code; the first version of it, before the repairs of `kpoint.py`, gave exactly the same l, ū, margins, densities and c_w² at all 18, and the same margins for both pairs (a, b).

| k | lambda_1 in, Ry | ū − l | margin of (8) | c_w | CPU s |
|---|---|---|---|---|---|
| Γ | [−0.393227708, −0.393227349] | 3.6e-7 | 0.284u | 0.5993, 0.6510 | 5.9 |
| L | [−0.229301205, −0.229300637] | 5.7e-7 | 0.0406u | 0.5985, 0.6477 | 4.5 |
| X | [−0.184174640, −0.184174021] | 6.2e-7 | 0.260u | 0.5967, 0.6427 | 6.8 |
| (1, ½, 0) | [−0.179666404, −0.179665780] | 6.3e-7 | 0.509u | 0.5968, 0.6427 | 5.7 |
| (⅓, ⅓, ⅓) | [−0.279146028, −0.279145526] | 5.1e-7 | 0.117u | 0.5986, 0.6485 | 4.9 |
| 13 others | | up to 6.4e-7 | from 0.0429u | up to 0.5993, 0.6509 | 4.5 to 8.4 |

The mean is 5.9 CPU s, of which c_w takes about 0.5; peak memory 0.27 GB; 20 kB of log. The machine was shared. At a higher load, 15 orbits with one pair took 7.3 s on average. The neighbours of (1, ½, 0) and of L in the grid are among the 18.

**The global part**, timed at the full size of 1240 orbits with copies of the measured results in place of the missing ones: 3 to 6 CPU s for the sum, 0.5 for the potential and its tail, 1 to 2 for the list of orbits; 0.1 GB. Its energy means nothing and is not given.

### The small model [tested]

[`test_rhfpsp_check.py`](../tests/test_rhfpsp_check.py) runs everything on a potential of the same form, with Z = 12, r_loc = 0.8 bohr, |G|² ≤ 48 and an 8³ grid (29 orbits), and compares it with a float SCF. It has a wide gap, so that such a small grid is enough. The result is
−6.7368 ≤ E_inf ≤ 0.4708 Ry with the shorter r = 7 of the tests, and an upper bound of −3.4634 with r = 20; the float energy is −6.7177. This is a crude enclosure: nearly all of the width is the density term, 2B above all. So the test shows that the program is consistent, not that it is sharp.

- A true claim is VERIFIED, a false one REFUTED, one inside the enclosure UNKNOWN.
- The bounds hold against floats: l and ū; A_f and B against the grid errors measured with a finer grid, and all of A_f, B and alpha against our own evaluation of the formulas; c_w against long direct sums; D; the part of the density beyond the cutoff.
- Rejected: an orbit missing, listed twice or with a wrong size; a log from another rho, m, nu, U, b, t, cutoff or source file; U above which a level lies; a pair that is not proven; a wrong gap; a certificate without the tail; a k so far out that int64 would wrap; values in the log of a wrong type, range or length, even with a matching hash; source files that change during a run; arguments that the command would ignore; `--recompute` while another run writes the log, or if LOG.old is the log itself.
- A failure of the float eigensolver counts as "not proven" at that k-point and does not end the run.
- Printed bounds lie on the safe side of the exact numbers.
- A run killed with SIGKILL while two processes were at work, then started again with a torn last line, gave the same enclosure as an uninterrupted one. This was done once by hand. The test suite does it by cutting the log.

### Go or no-go [estimate]

**Go.** Nothing in this table is proven for the full grid.

| | bar | projected | from |
|---|---|---|---|
| width, Ry per cell | 1e-3 | 5.7e-4 | below |
| CPU-hours | 4 | 2.1; 1.6 to 3.0 if every orbit took as long as the fastest or slowest of 18 | 1240 · 5.9 s + 200 s for (3)' + 10 s |
| certificate | 5 MB | 0.034 MB | the draft |
| memory | 4 GB | 2.5 GB for (3)', then 2 · 0.3 GB | measured |

The log is not part of the certificate and would have about 25 MB.

All numbers in this table are rounded up:

| term of the width, Ry | projected | rests on |
|---|---|---|
| 4A_f | 4.78e-5 | enclosure |
| 4τ | 4.41e-5 | enclosure |
| 2⟨ū − l⟩ | 1.1e-6 | mean over 18 orbits |
| ½(\|rho~ − rho\| + alpha + 2B)² | 4.74e-4 | the next three |
| alpha = 0.0184 | | mean over 18 orbits, c_w = 0.651 at Γ taken as the largest |
| 2B = 0.0119 | | enclosure, with c_w = 0.600 at Γ: B takes c_w at t = 1.5, the t of the density, and alpha at t = 1 |
| \|rho~ − rho\| = 6e-4 | | the guess above. 2e-4 would give a width of 5.6e-4, and 1.5e-3 a width of 6.0e-4 |
| **width** | **5.7e-4** | |

What could make the run fail: an orbit where (8) has no margin, or a level above U. Neither showed up at the 18 orbits, nor at 21 more with one pair only, but the others have not been looked at. The command for the full run:

    office detach --log /tmp/helium-36.out -- 'uv run experiments/rhfpsp/check.py run experiments/rhfpsp/certificates/helium-36.json /tmp/helium-36.jsonl'

It uses two processes for the k-points and one for (3)', so about an hour on two free processors, and can be started again with the same line. `make.py claim` then puts in the two energies, and a second call of the same command gives the verdicts from the log.
