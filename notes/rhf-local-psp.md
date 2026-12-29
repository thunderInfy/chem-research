# A published local pseudopotential: fcc helium, tail bounds and the energy per cell

2026-12-28. This asks whether the full-zone energy enclosure of [rhf-kgrid-3d.md](rhf-kgrid-3d.md) ("the k-grid note"), built on
[rhf-3d.md](rhf-3d.md) ("the 3D note"), also works for a published pseudopotential, whose Fourier coefficients never end. Section 7
has a checker for one k-point, section 8 the checker for the energy per cell and its full runs.

**Result [checked].** For the model of section 1, over all 1661 k-point orbits of a 40³ grid, with the k-grid error and the tail of the potential included:

    −1.40586310  ≤  E_inf  ≤  −1.40535577  Ry per cell,   width 5.074e-4 Ry (rounded up).

**What this number means.** It is about one stated model: reduced Hartree–Fock, so no exchange and no correlation; a pseudopotential fitted for LDA, not for this model; one atom per fixed fcc cell at a = 7.4 bohr; states with the period of the lattice. It is not the energy of solid helium and is not to be compared with
experiment. Two constants that do not depend on the state are left out (section 1).

**What it rests on.** The proofs in this note and the two older ones, which language models have read as second readers, but no person has refereed and nobody has verified formally; the code of the checker; python-flint and FLINT; and the log of the run, which the final sum trusts. Section 8 has the details.
As a test from outside, the plane-wave code DFTK gives −1.4058218 Ry for the same model, inside the interval **[tested]** (end of section 8).

It took 3.14 CPU-hours, with a certificate of 34 kB. The bar we had set was 1e-3 Ry, 4 CPU-hours and 5 MB. A second full run, with the present files and a new log, took 3.12 CPU-hours and gave the same result in every field (section 8). An earlier run, on a 36³ grid and with a trial density that a bug in our float code had spoiled, gave an enclosure 0.0283 Ry wide, which is of no use; section 8 tells that story too.
Sections 3 and 5 are the estimates that led to the run. We keep them, marked as made before it.

- The endless potential is the easy part. Cutting it at |G| = 30 bohr⁻¹ costs 4.41e-5 Ry of width (rounded up) and one line of proof.
- The short core does need 600 Ry and 25,000 plane waves, but only for the trial vector, which never enters a matrix. The matrices have
  n ≈ 290 at each of 1661 k-points, and n = 2229 twice. This needs two bounds that the earlier notes do not have,
  (6) and (8). With the lower bound of the 3D note it would be n ≈ 10,000 at every k-point.
- The k-grid is what costs: m = 40.

Labels: **[proven]** on paper here, **[tested]** in floats, **[estimate]** float numbers that nothing certifies, **[conjectured]** neither. The
proofs have been read once by a second reader, a separate model (OpenAI gpt-6.3-astra, effort high) that saw this note, the k-grid note and the 3D
note and nothing else of the repository. It found no error in the bounds (1), (2), (6) to (9); the points it raised are corrected below. That is a
reading, not a formal proof, and it did not cover sections 3, 7 and 8, the older notes or any code. The programs had readings of their own, before and after
their repair (sections 7 and 8). The [paper](../papers/helium-crystal-energy/main.tex) was read twice, each time by a model of another family that had only `main.tex` and `numbers.tex`. The second reader had the corrected text and did not know of the
first reading. It rederived the lemmas and recomputed lattice sums, constants, orbit counts and budget in ordinary floating point. It found no contradiction to the interval, no false bound and no gap in the proofs, but several imprecise
statements. It has not seen the corrections made after that, and neither reading is a proof check. The float script is [`estimate.py`](../experiments/rhfpsp/estimate.py),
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
cell 2 · (2/Ω)[2πZ r_loc² + (2π)^{3/2} r_loc³ (C1 + 3C2)] = −0.000137 Ry. An energy to be compared with another code needs both added back, unless that code can leave them out too, as DFTK can (end of section 8).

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

So S_1 − λ positive definite is enough, and that is a statement about one n×n matrix. Q does not use sum|W_G| = 28.5 Ry here, which would need E above it with room to
spare; (3)' takes its place, with b at most 5.0 Ry. The count of (3)' itself still uses it, at k = 0 only.

### A sharp lower bound on lambda_1 [proven]

Let v and ū be as above, r = Hv − ū v, let nu satisfy (7) and ū < nu, and let a, b satisfy (3)' with 0 < a < 1. For 0 ≤ σ ≤ 1 put

    A_K = σ (a T_K − b) + (1 − σ) nu − ū.

If A_K > 0 for all K, then

    lambda_1  ≥  l := ū − sum_K |r_K|² / A_K.      (6)

*Proof.* Let x = αv + y with y ⊥ v, |x| = 1, x in the form domain. r ⊥ v by the choice of ū, so ⟨v, H y⟩ = ⟨r, y⟩. On y both ⟨y, Hy⟩ ≥ nu|y|² and
⟨y, Hy⟩ ≥ ⟨y, (aT − b) y⟩ hold, hence also their average with weights 1 − σ and σ. With |α|² + |y|² = 1,

    ⟨x, Hx⟩ − ū  =  2 Re(ᾱ⟨r, y⟩) + ⟨y, (H − ū) y⟩  ≥  −2|α| |⟨r, y⟩| + ⟨y, A y⟩  ≥  −|α|² ⟨r, A⁻¹ r⟩  ≥  −⟨r, A⁻¹ r⟩,

because 2|α||⟨r, y⟩| ≤ |α|² ⟨r, A⁻¹r⟩ + ⟨y, A y⟩. ∎

σ = 0 is Temple's inequality, ū − |r|²/(nu − ū). The residual of a plane-wave vector sits at high |K|, where A_K is large, so σ > 0 gains a factor 40 to 120 here. r has finitely
many entries because V^c and rho are finite sums. It is a convolution, so its cost is about linear in the number of waves. A test checks (6) on random matrices **[tested]**.

So per k-point a checker needs: v and r by an exact convolution, one positive-definiteness proof for (8), and (6).

## 3. Cost [estimate]

All numbers in this section that depend on rho were computed again after the repair of the float density (section 8).

**Energy against Ecut.** Self-consistent on the 2×2×2 grid, Ry:

| Ecut | waves at Γ | E per cell | occupied levels | next level | sum\|W_G\| |
|---|---|---|---|---|---|
| 20 | 169 | −0.9904177 | −0.2788 to 0.0217 | 0.6420 | 18.5 |
| 40 | 411 | −1.2224392 | −0.2943 to −0.0357 | 0.6371 | 25.2 |
| 80 | 1243 | −1.3485965 | −0.3137 to −0.0609 | 0.6346 | 28.3 |
| 120 | 2229 | −1.3795313 | −0.3172 to −0.0677 | 0.6340 | 28.5 |
| 160 | 3479 | −1.3884394 | −0.3185 to −0.0695 | 0.6338 | 28.5 |
| 200 | 4909 | −1.3913530 | −0.3189 to −0.0701 | 0.6337 | 28.5 |

So the energy still moves by 3e-3 Ry between 160 and 200 Ry. The reason to doubt was right: the core needs hundreds of Ry.

**Levels** (4×4×4 grid, 200 Ry): E = −1.404401, occupied −0.330 to −0.083, lowest empty level 0.635 (at L), gap 0.72 Ry. The occupied band is 0.25 Ry wide. That is not narrow, contrary
to what we expected: it is about a third of the gap. We ask for lambda_2 ≥ nu = 0.625, which leaves 0.010 Ry for (8). Without slack this gives mu = 0.271 and g = 0.354. The checker takes g slightly smaller (section 7).

**b(a)** from one Schur complement at k = 0, Ecut 120 (n = 2229), as (3)' needs it, and rounded up for use:

| a | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 | 0.65 |
|---|---|---|---|---|---|---|
| minus the lowest level of (1 − a)T + W at 300 Ry | 0.600 | 0.937 | 1.454 | 2.199 | 3.254 | 4.763 |
| from the Schur complement | 0.602 | 0.943 | 1.467 | 2.228 | 3.326 | 4.969 |
| used | 0.61 | 0.95 | 1.48 | 2.24 | 3.35 | 5.0 |

The largest |ζ| in Lemma 1 is 0.071 bohr⁻¹, at a = 0.35. **c_w** for t = 0.25, 0.5, 1, 2, 4, 8: 0.935, 0.744, 0.638, 0.550, 0.471, 0.400.

**The linear part against the cutoff of the trial vector.** Mean over the 2×2×2 grid:

| Ecut | waves | ⟨ū⟩ | ⟨ū − l⟩ from (6) | from Temple |
|---|---|---|---|---|
| 200 | 4824 | −0.14485078 | 5.1e-3 | 2.2e-1 |
| 300 | 8904 | −0.14551437 | 3.8e-4 | 2.4e-2 |
| 400 | 13720 | −0.14556360 | 3.5e-5 | 2.8e-3 |
| 500 | 19166 | −0.14556793 | 4.0e-6 | 4.0e-4 |
| **600** | 25092 | −0.14556841 | **5.6e-7** | 6.7e-5 |

**The same with the 3D note's step 3**, where Ecut is the size of the matrix. A Rayleigh quotient of S, so the true loss is at least this:

| Ecut | 60 | 100 | 150 | 200 | 250 | 300 | 400 |
|---|---|---|---|---|---|---|---|
| waves at Γ | 821 | 1687 | 3143 | 4909 | 6735 | 8873 | 13635 |
| ⟨lambda_1 − l⟩ with sum\|W_G\| on Q | 1.6e-2 | 2.5e-3 | 3.7e-4 | 7.0e-5 | 1.5e-5 | 3.6e-6 | 2.5e-7 |

It converges faster with Ecut than (6), but alpha²/2 = 301 ⟨ū − l⟩ by (9)', so 1e-3 needs about 1e-6: n ≈ 10,000, dense, at more than 1000 k-points. That is a no-go by itself.

**The k-grid.** Orbits under the 48 operations; the last columns are the width (11)' for four values of ⟨ū − l⟩, with |rho~ − rho| = 0.003:

| m | orbits | 4A_f | 2B² | 4e-6 | 2e-6 | 1e-6 | 5e-7 |
|---|---|---|---|---|---|---|---|
| 28 | 624 | 4.6e-3 | 4.5e-1 | 5.1e-1 | 4.9e-1 | 4.8e-1 | 4.7e-1 |
| 32 | 897 | 8.8e-4 | 2.0e-2 | 3.2e-2 | 2.8e-2 | 2.6e-2 | 2.4e-2 |
| 34 | 1059 | 4.0e-4 | 4.3e-3 | 1.0e-2 | 8.5e-3 | 7.2e-3 | 6.4e-3 |
| 36 | 1240 | 1.8e-4 | 9.4e-4 | 4.5e-3 | 3.2e-3 | 2.5e-3 | 2.0e-3 |
| 37 | 1330 | 1.2e-4 | 4.4e-4 | 3.2e-3 | 2.2e-3 | 1.6e-3 | 1.2e-3 |
| 38 | 1440 | 8.0e-5 | 2.1e-4 | 2.5e-3 | 1.6e-3 | 1.1e-3 | 7.9e-4 |
| 39 | 1540 | 5.4e-5 | 9.9e-5 | 2.1e-3 | 1.2e-3 | 8.0e-4 | 5.5e-4 |
| **40** | **1661** | 3.6e-5 | 4.7e-5 | 1.8e-3 | 1.0e-3 | 6.2e-4 | **4.0e-4** |
| 41 | 1771 | 2.4e-5 | 2.2e-5 | 1.6e-3 | 8.8e-4 | 5.1e-4 | 3.1e-4 |
| 42 | 1903 | 1.6e-5 | 1.1e-5 | 1.5e-3 | 7.9e-4 | 4.4e-4 | 2.6e-4 |
| 44 | 2168 | 7.5e-6 | 2.4e-6 | 1.3e-3 | 6.9e-4 | 3.7e-4 | 2.0e-4 |
| 48 | 2769 | 1.6e-6 | 1.2e-7 | 1.2e-3 | 6.2e-4 | 3.2e-4 | 1.6e-4 |

Near m = 40 the density part B falls by a factor of about 1.45 per unit of m, and B² by 2.1. The gap is smaller than in our first estimate, so the grid has to be finer: with the trial vectors at 600 Ry (5.6e-7), m = 37 does not reach 1e-3, m = 38 just does, and m = 40 has nearly a factor 2 in hand.

**Where rho comes from.** |rho~ − rho| enters (11)' under the square, next to alpha + 2B = 0.029. For a total of 1e-3 it may be up to about 0.014. Measured density
terms ½|rho~ − rho|²:

- rho iterated at 120, 200, 300 Ry against trial vectors at 600 Ry, same 4×4×4 grid: 9.8e-5, 1.8e-6, 3.7e-8.
- grid 4³ against 2³, 6³ against 4³, 8³ against 6³, at 80 Ry: 2.7e-4, 3.5e-9, 1.9e-9. With the wrong density the last two were 2.2e-6 and 1.1e-6.

So rho from an 8×8×8 grid at 600 Ry should do. This section assumes |rho~ − rho| = 0.003, which is cautious. The full run gave 1.19e-5, rounded up (section 8).

**Error split** at m = 40, trial vectors at 600 Ry, R = 30, without slack in g (section 8 has the one of the full run):

| part | Ry |
|---|---|
| k-grid, 4A_f | 3.6e-5 |
| density, ½(\|rho~ − rho\| + alpha + 2B)² with 0.003, 0.019, 0.010 | 4.9e-4 |
| of this, trial vectors alone, alpha²/2 | 1.7e-4 |
| linear, 2⟨ū − l⟩ | 1.2e-6 |
| tail of V, 4τ, rounded up | 4.41e-5 |
| **width** | **6e-4** |

At 80 Ry the energy is −1.3617300, −1.3616705 and −1.3617632 Ry on the 4³, 6³ and 8³ grids. It moves by up to 1e-4 Ry without settling, while the density hardly changes. We think that this is the cutoff, which selects other plane waves
at every k **[conjectured]**. An earlier version read such a change (2e-4 Ry then) as the k-grid error; that is withdrawn.

**Time per k-point, rehearsal without enclosures.** `estimate.py kpoint 40 5` does the work of a checker at L and four random points of the 40³ grid: trial vector at 600 Ry rounded to integers, its residual and density by exact convolution
(Kronecker substitution, `fmpz_poly`), (6), and (8) with E = 30 Ry, F = 300 Ry, c = 2, all matrix products exact.

| | at L | the four others |
|---|---|---|
| ū − l from (6) | 5.6e-7 | 3.8e-7 to 6.2e-7 |
| n in (8) | 272 | 279 to 291 |
| plane waves in Q_1 | 8578 | similar |
| margin of S_1 − λ | 0.0098 | 0.13 to 0.17 |
| λ | 5.4e-4 | similar |
| CPU s: solve / residual / density / count | 2.1 / 1.0 / 0.5 / 1.7 | |
| CPU s, all | 5.2 | 4.9 to 6.4 |

1661 × 5.5 s = **2.5 CPU-hours**. The counts for (3)', one for each of up to six values of a at n = 2229, add minutes.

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

**The rounding term is negligible.** At n ≈ 300 and 30 bits it is 3e-7 against a spectral margin of 0.01, and ‖R‖ is proportional to 2^−bits, so 20 bits would do. For (3)' it is 4.5e-6 against at least
1e-3 of room in the b we use. `fmpz_mat` is fast enough, so nothing needs the BLAS assumption.

**Rump's a priori bound** (2006) shows positive definiteness from the mere success of a float Cholesky factorisation, with a shift of the order of n · 1.1e-16 · trace. For n = 290 that is about 2e-10, much smaller than ‖R‖, and it saves the
product. It needs a rounding model for the BLAS and LAPACK in use. We quote its form from memory and did not read the paper. As the exact product costs 0.2 s, there is no reason to take it.

## 5. Verdict

**Go**, for helium at a = 7.4 bohr. This was the decision before the full run; the last column is what the run gave.

| | bar | estimate before the run | full run [checked] |
|---|---|---|---|
| width, Ry per cell, rounded up | 1e-3 | 5.0e-4; 5.7e-4 if ū − l were everywhere as large as the largest seen | 5.074e-4 |
| CPU-hours to check | 4 | 3.2; 2.1 to 4.8 if every k-point took as long as the fastest or the slowest of 24 | 3.14, and 3.12 in the second run |
| certificate | 5 MB | 0.03 MB | 0.034 MB |

with m = 40 (1661 orbits), trial vectors at 600 Ry (25,000 waves), matrices of n ≈ 290. The terms are in section 8. Since helium passes, we did not look at a compressed cell or at another potential, and nothing here says how those would do.

(10)' was not computed for helium. If it gains the factor 8 in alpha² it gave for the other crystals, a lower cutoff for the trial vectors would do.

**Least certain** before the run, and what the run says:

1. **The time.** It was projected from 24 of 1661 orbits, on a machine shared with other jobs. The mean of 18 was 6.8 CPU s and that of six more, later, 4.5. The first full run had a mean of 6.68 and the second one 6.64, both on the same shared machine; under another load or on another machine the time may differ more.
2. **The margin at L** is 0.0134u = 0.0096 Ry, the smallest of the 24 orbits. We expected no smaller one, and there is none among the 1661. The lowest level is below U at every orbit, too.
3. **The steepness in m.** B² changes by 2.1 per unit of m, so a few percent in |ζ| decide about one or two units of m. The width stays below 1e-3 down to m = 38 **[estimate]**. The run is for m = 40 only.
4. **|rho~ − rho| against the 40³ grid** had not been computed. It was 1.05e-5 on the 8³, 12³ and 16³ grids, without the part beyond the cutoff. This is the term that spoiled the 36³ run. The full run on the 40³ grid gives 1.19e-5 with that part, against 1.2e-5 projected.
5. **c_w and the band edges.** c_w does not depend on rho. Over all 1661 orbits it is largest at k = 0, ū is highest at (1, ½, 0) and the margin of (8) is smallest at L, as at the orbits we had looked at.
6. **The proofs of (1), (2), (6) to (9)** have been read once, by a separate model (see the top); no error was found in the bounds. That is not a formal proof, and
   sections 3, 7 and 8, the older notes and the code were not part of it. Sections 7 and 8 have had the second readings they mention, also by models; `kpoint.py` and `check.py` were read again after the repairs.
7. (3)' is proven for a = 0.35 and 0.65 only. The k-grid part of the table in section 3 uses up to six values of a, the others with float estimates of b. The checker uses only 0.35 there.

**Not covered:** exchange and correlation, nonlocal parts (which almost all other elements in these tables have), N > 1 for (6) and (8), anything about real helium.

## 6. What we read

- Hartwigsen, Goedecker and Hutter (1998), Phys. Rev. B 58, 3641, [arXiv cond-mat/9803286v1](https://arxiv.org/abs/cond-mat/9803286): the form of the potential and table I, as extracted text.
- Goedecker, Teter and Hutter (1996), Phys. Rev. B 54, 1703, [arXiv mtrl-th/9512004v1](https://arxiv.org/abs/mtrl-th/9512004): the form of the potential and its tables 5 and 6, as extracted text.
- CP2K, [`data/GTH_POTENTIALS`](https://raw.githubusercontent.com/cp2k/cp2k/master/data/GTH_POTENTIALS), master branch, header "Last update (02.04.2024, MK)", accessed 2026-12-28: the helium entry.
- Herrero (2008), [arXiv 0804.0538v1](https://arxiv.org/abs/0804.0538): only the passage that quotes the lattice constant of Thomlinson, Eckert and Shirane (1978), Phys. Rev. B 18, 1120. We did not read the 1978 paper.
- Herbst, Levitt and Cancès (2021), "DFTK: A Julian approach for simulating electrons in solids", JuliaCon Proceedings 3(26), 69, [doi 10.21105/jcon.00069](https://doi.org/10.21105/jcon.00069): the reference for DFTK. We checked the citation and read parts of the program's source, not the paper.
- Rump (2006), "Verification of positive definiteness": **not read.**

In this repository: rhf-3d.md, rhf-kgrid-3d.md, dft-scoping.md, `experiments/rhf3/check.py`, `experiments/rhf1k/estimate3d.py`. What others have certified, and what we may say about precedent, is in
[prior-art-certified-energies.md](prior-art-certified-energies.md). (6) is a weighted form of Temple's inequality and (7) a standard rank-one argument; we claim neither as ours.

## 7. A checker for one k-point

[`kpoint.py`](../experiments/rhfpsp/kpoint.py) proves the per-k-point part of the certificate with enclosures, for the trial density in
[`rho.json`](../experiments/rhfpsp/rho.json) (floats, rounded). **What is marked [checked] in this section was run with our first `rho.json`, nu = 0.617, U = −0.180 and the pairs (0.35, 1.60) and (0.65, 5.1).** That rho came from the
wrong float density of section 8. The statements about single k-points hold all the same: they are about the potential of the rho they were run with, whatever that rho is. They say nothing about the levels in the present rho,
which section 8 has, with nu = 0.625, U = −0.082 and new pairs. The command line of `kpoint.py` uses these values, those of `helium-40.json`; `check.py` passes the values of its certificate.
For a rational k it returns, or fails: lambda_1 ∈ [l, ū]; at most one level below nu;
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

**After the repairs** `kpoint.py` was read twice more, again by language models. One reader, of another model family, was cut off after its own search for errors and before it compared with the list above; it found no error on the path that the helium certificate takes. The other, of the same
family as the model that wrote the repairs, read all of it. It found the errors above repaired and no input that gives a false bound or count. It had seen a summary of the list, so its own search was not blind. It bounded every 64-bit intermediate value for this certificate by about 4.61·10^18, half of 2^63.
It had neither numpy nor python-flint and did not run the checker or its tests. It noted one label: the program prints "sum |W_G|" as an upper bound, but it is the sum of the rounded coefficients, and the true sum can be larger by up to δ. The proof needs the rounded sum, and nothing uses the print.

### Slack in g

We fix U first, have ū ≤ U checked at every k, and set mu = (nu + U)/2, g = (nu − U)/2. The slack is there for k-points that we have not looked at; the errors of ū (δ and rounding, 5e-10 Ry) are much smaller. With nu = 0.625 and the present rho the highest ū found is −0.083254, at (1, ½, 0).
We take U = −0.082, a slack of 1.25e-3 Ry. **[estimate]** at m = 40 with |rho~ − rho| = 1.2e-5, energies in Ry:

| | no slack, U = −0.0832 | **U = −0.082** | U = −0.080 | U = −0.075 |
|---|---|---|---|---|
| mu, g | 0.2709, 0.3541 | **0.2715, 0.3535** | 0.2725, 0.3525 | 0.2750, 0.3500 |
| k-grid, 4A_f | 3.58e-5 | **3.68e-5** | 3.84e-5 | 4.29e-5 |
| alpha, 2B | 0.01850, 0.00960 | **0.01852, 0.00986** | 0.01856, 0.01030 | 0.01867, 0.01151 |
| width | 4.76e-4 | **4.85e-4** | 5.01e-4 | 5.44e-4 |

The slack costs 9e-6 Ry, or 2%. With U = −0.082 the width is 2.2e-3 at m = 36, 9.0e-4 at 38, 6.4e-4 at 39, 3.9e-4 at 41 and 3.3e-4 at 42. The checker's own numbers at 18 orbits gave 4.92e-4 at m = 40: its c_w is a little larger. The full run gives 5.074e-4, since alpha is larger than those orbits suggested (section 8).

### |rho~ − rho|

**Withdrawn.** This place had a table of one float step from the first `rho.json` (4.3e-5, 8.1e-4 and 1.1e-3 on the 8³, 12³ and 16³ grids) and the value 1.5e-3 drawn from it. The step used the wrong density, so rho was tested against the same mistake that had made it.
The 36³ run found 0.207. Section 8 has the numbers of the repaired step.

### Measured

**Proved [checked]** at 12 orbits of the 36³ grid: L, Γ, (1, ½, 0) and nine drawn at random. All pass with nu = 0.617, U = −0.180, c = 3, E = 42u = 30.3 Ry and F = 416u = 300 Ry. For example, lambda_1 at L lies in [−0.229759827, −0.229759259] Ry for the potential of that rho.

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
separate that from the differences between k-points. The run after the repairs took 5.5 to 7.5 s, 6.10 on average, so the added checks cost nothing visible; we keep the older times in the tables. The two counts below
took 112 and 118 s this time. Peak memory: 0.29 GB. The enclosures of all V_G, once: 0.5 s.

**The time of the full run** is in section 8, next to its projection.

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
| 4N · uδ | 1.9e-9 | width of the energy | 5e-4 |
| tail τ; of this, (2) beyond 42.5 bohr⁻¹ | 1.11e-5; 8.5e-12 | 4Nτ = 4.5e-5 of width | 5e-4 |
| λ | 5.3e-4 to 6.0e-4 | S_1 | margin 0.029 here, 0.0096 with the present rho, after all three |
| ε, rounding of B | 3.1e-6 | nu | the same |
| ‖R‖_∞ of (9) | 2.6e-7 | S_1 | the same |
| density beyond 30 bohr⁻¹, dual norm | 1.1e-6 to 1.7e-6 | \|rho~ − rho\| | 1.2e-5, which contains it |
| rounding of the density | 2^−61 per coefficient | rho~_G | |

**False claims are rejected** **[tested]** in [`test_rhfpsp_kpoint.py`](../tests/test_rhfpsp_kpoint.py): nu above lambda_2, a b that leaves D or A_K not positive, a false b in the count for (3)', a wrong density, a claimed l that a perturbed trial vector does not support, too much of the
second level in v, U below ū, a wave missing from Q_1 or listed twice, one changed w_G, a coefficient changed on one side only (so that the matrix is not symmetric), and each input of the second reading. Most of these run on a small model with the potential cut at |G|² = 48, where all levels are known from a full diagonalisation. The counts at n = 2229 take
minutes and are not in the test suite.


## 8. The checker for the energy per cell

[`check.py`](../experiments/rhfpsp/check.py) turns a certificate into an enclosure of E_inf for V itself, tail and k-grid error included, or prints UNKNOWN. [`make.py`](../experiments/rhfpsp/make.py)
writes the certificate; nothing in it is trusted. The first run over a whole grid, 36³, had a bad rho, and its enclosure is of no use (next). Two full runs on the 40³ grid followed, with the rho of the certificate [`helium-40.json`](../experiments/rhfpsp/certificates/helium-40.json).
Both give the enclosure at the head of this note; "The two full runs", below, has the numbers.

### The 36³ run, and what was wrong

The run over the 1240 orbits of the 36³ grid, with the sources of commit f7a6bd8, nu = 0.617 and U = −0.179, ended with

    −1.42098944  ≤  E_inf  ≤  −1.39270384  Ry per cell.

As far as the checker is sound, this is a valid statement about the model of section 1: nothing in the proof asks that rho be good, and a bad one only makes the enclosure wide. The width is 0.0283 Ry where we had projected 5.7e-4, too wide to be of use. One term was responsible:

| term | projected | 36³ run [checked], rounded up |
|---|---|---|
| 4A_f | 4.78e-5 | 4.78e-5 |
| 4τ | 4.41e-5 | 4.41e-5 |
| 2⟨ū − l⟩ | 1.1e-6 | 1.11e-6 |
| alpha, 2B | 0.0184, 0.0119 | 0.0187, 0.0119 |
| **\|rho~ − rho\|** | **6e-4** | **0.207** |
| time, CPU-hours | 2.1 | 2.1 |

**The cause.** For k ≠ 0 the plane-wave coefficients of a state are real but not equal at G and −G, so psi(r) is complex. Our float code formed the density as psi² instead of |psi|². It did so in three places: the self-consistent iteration and a comparison in `estimate.py`, and the step in `measure.py` that was to test the result. At k = 0,
where psi is real, both are the same. So `rho.json` was nearly a fixed point of a wrong map. The checker does not use this code: it forms the density from integers, and it was right.

**Why nothing showed it.**

- The number of electrons, the coefficient at G = 0, was set to 2 by hand. Computed, it is 1.90 to 1.95 in the three small problems of the new tests, and between 1.15 and 1.96 at four k-points of helium. The checker's log has no G = 0 either, because nothing in the proof depends on it.
- The number that should have warned us, |rho~ − rho|, was only ever estimated with the wrong density. The trials of the checker at 18 orbits returned densities, but we did not compare them with anything.
- The tests had an independent, correct float iteration for the small model and compared the checker with it, but not the code that makes `rho.json`.

**The repair.** The density of a state is now computed in one function, `Crystal.density`, for all three places. It takes |psi|² and stops with an error unless it finds two electrons. Tests that failed before ask for two electrons at k ≠ 0 and for the coefficients that `kpoint.density` gets from the same vector in exact arithmetic
([`test_rhfpsp_density.py`](../tests/test_rhfpsp_density.py)); another compares |rho~ − rho| of the checker and of the floats on the grid of the small model. We looked at the other squares of Fourier transforms under `experiments/` and `tests/`: they take the modulus. Where a density is formed without a transform, it is an autocorrelation, which is right for every k.

**What changed.** The first three rows are at 200 Ry on the 4³ grid:

| [estimate] | with the wrong density | now |
|---|---|---|
| energy per cell, Ry | −1.420356 | −1.404401 |
| top of the band; lowest second level, Ry | −0.182; 0.647 | −0.083; 0.635 |
| gap, Ry | 0.83 | 0.72 |
| nu, U | 0.617, −0.179 | 0.625, −0.082 |
| pairs (a, b) | (0.35, 1.60), (0.65, 5.1) | (0.35, 1.48), (0.65, 5.0) |
| width at m = 36 | 5.7e-4 | 2.2e-3 |
| m, orbits | 36, 1240 | 40, 1661 |
| width projected before the run | 5.7e-4 | 5.0e-4 |
| CPU-hours projected before the run | 2.1 | 3.2 |
| an error in rho after one step | times 0.32 | times −0.89 |

The potential, its tail, c_w, the small model and sections 2 and 4 do not depend on rho, apart from the few numbers there that quote b, sum|W_G|, a gain or a margin. Everything in section 3 that does was computed again.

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

`--recompute` starts without the old log. It locks it, so the log of a run in progress stays where it is, renames it to LOG.old and creates the new one only if no file of that name exists. Otherwise it stops. The two worker processes load the source files anew, and each compares the files on disk with the hash of the run once, at its start. If they differ, it stops. A change after that is not noticed, nor one that was made and undone, nor one between the import of a file and the hash. So nothing may be edited during a run.

What the program prints as a bound is rounded outward from exact numbers: the width, its terms and c_w up, the margins and 2⟨l⟩ down. Times and memory are rounded to nearest.

The conditions on which soundness depends raise an exception and are not `assert`s, which `python -O` drops, in `kpoint.py` and the older checkers it imports as well. No `assert` is left in the six hashed files. The last one, in `split_product` of `estimate.py`, belonged to a float estimate that the checker does not call; it became an exception before the second full run.

**Second reading.** This section and `check.py` have had a second reading. It found that `--recompute` could use old results: if LOG and LOG.old were two names of one file, the rename did nothing. This is repaired. The reader had no numpy and no python-flint and did not run the real program, so the numbers here have not been reproduced by that reading.

After the repairs a language model of another family read `check.py` again in full, with the earlier findings at hand. It found no defect that affects a single run with a new log and unchanged files. The reuse of old results is repaired except for a small gap: `--recompute` creates the new log and then locks it, and uses what is in it by then, so
another program that writes between the two steps can put results in. They would have to carry the same hash, or be forged, and the final sum trusts the log against forgery anyway. This reader ran parts of the program with the numerical work replaced by stubs, and recomputed the hash of the run and the list of orbits. It did not run the solver or the tests and did not see the log.

A run that uses nothing old: a fresh checkout, a log name that does not exist yet, one run on it, and no edit until it ends.

**When `check.py` or `kpoint.py` is next changed** for another reason, and so needs a full run anyway:

- `Log.begin` should refuse a file that is not empty after locking it;
- `--recompute` should start with an empty table and not read the log;
- duplicate names in the JSON files should be rejected;
- `kpoint.py` should add δ to the sum |W_G| it prints;
- two different rows for one task should be refused. Today the first row wins when a log is read, and the last one within a run. Neither can have acted in our two full runs: each log has 1663 rows for 1663 tasks (counted afterwards).

### U, and the pairs (a, b)

**nu = 0.625, U = −0.082 Ry.** The second level is lowest at L, 0.6354 Ry, and (8) needs some room below it; nu = 0.63 would take 3e-5 Ry off the width **[estimate]** and halve that room. The highest ū of the full run is −0.08325 Ry at (1, ½, 0), 1.25e-3 below U. So mu = 0.2715, g = 0.3535.

**Two pairs: a = 0.35, b = 1.48 and a = 0.65, b = 5.0.** A_f, B and alpha use only the first. The second is for (8). With the old rho we had first left it out, and every orbit we tried passed, but with little room between Γ and L. For the potential of that rho **[checked]**:

| k | margin of (8), first pair only | both pairs |
|---|---|---|
| Γ | 0.032u | 0.28u |
| (5/18, 5/18, 5/18) | 0.017u | 0.16u |
| (⅓, ⅓, ⅓) | 0.017u | 0.11u |
| L | 0.039u | 0.040u |

We did not repeat this comparison with the present rho, nor the search for a better single a or a mixture.

**Both pairs are proven with the present rho [checked]**, as (3)' at k = 0 with n = 2229, one after the other:

| a | b, Ry | margin | CPU s | peak memory |
|---|---|---|---|---|
| 0.35 | 1.48 | 0.0177 Ry | 101 | 2.5 GB |
| 0.65 | 5.0 | 0.0406 Ry | 83 | 2.5 GB |

### A self-consistent rho [estimate]

**One step does not shrink an error by much.** On the 4³ grid at 300 Ry each change is 0.89 times the one before, with the opposite sign. The factor 0.32 of an earlier version belonged to the wrong map and is withdrawn, with the "better rho" made with it. So we take rho + 0.65 (rho~ − rho) as the new rho. If all factors
lie between −0.89 and 0, that leaves at most 0.35 of any error. We measured only the slowest one, on that grid.

The start is a self-consistent rho on the 4³ grid at 300 Ry. Then, each time before the damped step:

| cutoff, grid | \|rho~ − rho\| |
|---|---|
| 300 Ry, 8³ | 1.34e-4, 3.17e-5, 7.6e-6 |
| 600 Ry, 8³ | 2.61e-4, 8.8e-5 |
| 600 Ry, 12³ | 3.0e-5 |
| the final `rho.json` at 600 Ry, on 8³, 12³ and 16³ | 1.05e-5, 1.05e-5, 1.05e-5 |

This took less than 1.5 CPU-hours. From the 12³ to the 16³ grid rho~ changes by 1.8e-8, so we expected 1.05e-5 on the 40³ grid too, and 1.2e-5 with the part beyond 30 bohr⁻¹. The full run gives **1.19e-5** with that part **[checked]**, rounded up. The width hardly depends on it: 1e-4 would add 3e-6 Ry, and 1e-3 would add 3e-5.

**Compared with the checker**, which would have caught the mistake:

- *k by k.* At 18 orbits of the 40³ grid, the density in the log of `check.py` against the repaired float density at the same k: the float code finds 2.000000000 electrons everywhere, the largest difference of a coefficient is 1.5e-7, and the largest dual norm of a difference is 2.0e-7. The dual norms of the densities themselves are 1.0 to 1.7.
- *A complete grid.* On the 8³ grid (29 orbits) `check.py` gives |rho~ − rho| ≤ 1.19e-5 **[checked]**, of which 1.42e-6 beyond the cutoff. The floats give 1.04e-5 up to the cutoff. The two rho~ differ by 5.4e-8.
- *The old run.* The mean of the densities in its log differs from the old rho by 0.20693, as the run says.

`measure.py compare` and `measure.py whole` do the first two.

### Measured before the full run

**Per k-point**, at 24 orbits of the 40³ grid, all **[checked]**: at most one level below nu, ū ≤ U, l and ū, density. One process, everything included. c_w is given at t = 1.5 and t = 1. Bounds are rounded outward: ū − l and c_w up, the margin down.

| k | lambda_1 in, Ry | ū − l | margin of (8) | c_w | CPU s |
|---|---|---|---|---|---|
| Γ | [−0.330642366, −0.330642043] | 3.3e-7 | 0.307u | 0.5993, 0.6510 | 8.2 |
| L | [−0.141219125, −0.141218561] | 5.7e-7 | **0.0134u** | 0.5985, 0.6477 | 6.0 |
| X | [−0.089252287, −0.089251634] | 6.6e-7 | 0.243u | 0.5967, 0.6427 | 6.7 |
| (1, ½, 0) | [−0.083255048, −0.083254414] | 6.4e-7 | 0.493u | 0.5968, 0.6427 | 7.3 |
| (13, 13, 13)/40 | [−0.206084082, −0.206083623] | 4.6e-7 | 0.117u | 0.5987, 0.6485 | 6.7 |
| (21, 19, 19)/40 | [−0.140978230, −0.140977666] | 5.7e-7 | 0.0153u | 0.5984, 0.6477 | 4.6 |
| 18 others | | up to 6.6e-7 | from 0.0159u | up to 0.5991, 0.6505 | 4.3 to 10.4 |

(⅓, ⅓, ⅓) is not on this grid; (13, 13, 13)/40 is near it. The margins at four orbits next to L are 0.0153u to 0.0184u, larger than at L. Two orbits next to (1, ½, 0) lie lower than that point, at −0.0834 and −0.0837 Ry.
The mean is 6.8 CPU s for the first 18 and 4.5 for the six next to L and (1, ½, 0), which were run later; peak memory 0.28 GB; 20 kB of log. The machine was shared.

For the potential of the 36³ run, the same results at all 1240 orbits of the 36³ grid **[checked]** have their smallest margin, 0.0406u, at L, and their highest ū, −0.179665, at (1, ½, 0). They took 5.96 CPU s per orbit on average and 13.9 at most.

### The small model [tested]

[`test_rhfpsp_check.py`](../tests/test_rhfpsp_check.py) runs everything on a potential of the same form, with Z = 12, r_loc = 0.8 bohr, |G|² ≤ 48 and an 8³ grid (29 orbits), and compares it with a float SCF. It has a wide gap, so that such a small grid is enough. The result is
−6.7368 ≤ E_inf ≤ 0.4708 Ry with the shorter r = 7 of the tests, and an upper bound of −3.4634 with r = 20; the float energy is −6.7177. This is a crude enclosure: nearly all of the width is the density term, 2B above all. So the test shows that the program is consistent, not that it is sharp.

- A true claim is VERIFIED, a false one REFUTED, one inside the enclosure UNKNOWN.
- The bounds hold against floats: l and ū; A_f and B against the grid errors measured with a finer grid, and all of A_f, B and alpha against our own evaluation of the formulas; c_w against long direct sums; D; the part of the density beyond the cutoff.
- Rejected: an orbit missing, listed twice or with a wrong size; a log from another rho, m, nu, U, b, t, cutoff or source file; U above which a level lies; a pair that is not proven; a wrong gap; a certificate without the tail; a k so far out that int64 would wrap; values in the log of a wrong type, range or length, even with a matching hash; source files that change during a run; arguments that the command would ignore; `--recompute` while another run writes the log, or if LOG.old is the log itself.
- A failure of the float eigensolver counts as "not proven" at that k-point and does not end the run.
- Printed bounds lie on the safe side of the exact numbers.
- A run killed with SIGKILL while two processes were at work, then started again with a torn last line, gave the same enclosure as an uninterrupted one. This was done once by hand. The test suite does it by cutting the log.

### Go or no-go: the projection made before the full run [estimate]

**Go**, but the time is less certain than the width. This subsection is what we wrote before the run, and nothing in it was then proven for the full grid. The next one compares.

| | bar | projected | from |
|---|---|---|---|
| width, Ry per cell | 1e-3 | 5.0e-4 | below |
| CPU-hours | 4 | 3.2; 2.1 to 4.8 if every orbit took as long as the fastest or slowest of 24 | 1661 · 6.8 s + 200 s for (3)' and the sum |
| certificate | 5 MB | 0.034 MB | the draft, without a claim |
| memory | 4 GB | 2.5 GB for (3)', then 2 · 0.3 GB | measured |

At the mean of the 36³ run it would be 2.8 CPU-hours. The log is not part of the certificate and would have about 33 MB.

The terms:

| term of the width, Ry | projected | rests on |
|---|---|---|
| 4A_f | 3.68e-5 | enclosure |
| 4τ | 4.41e-5 | enclosure |
| 2⟨ū − l⟩ | 1.1e-6 | mean over 18 orbits |
| ½(\|rho~ − rho\| + alpha + 2B)² | 4.11e-4 | the next three |
| alpha = 0.0187 | | mean over 18 orbits, c_w = 0.651 at Γ taken as the largest |
| 2B = 0.0100 | | enclosure, with c_w = 0.600 at Γ: B takes c_w at t = 1.5, the t of the density, and alpha at t = 1 |
| \|rho~ − rho\| = 1.2e-5 | | the checker on the 8³ grid, and floats up to 16³ |
| **width** | **5.0e-4** | |

If ū − l were everywhere as large as the largest of the 24, alpha would be 0.0210 and the width 5.7e-4. alpha is the largest part; a higher cutoff for the trial vectors would lower it, at more time per k-point.

What could have made the run fail: an orbit where (8) has no margin, or a level above U. Neither showed up at the 24 orbits, and the others had not been looked at.

### The two full runs [checked]

The program ran twice over all 1661 orbits of the 40³ grid. Both runs ended with

    −1.40586310  ≤  E_inf  ≤  −1.40535577  Ry per cell.

This is a statement about the model of section 1: reduced Hartree–Fock, so no exchange and no correlation; a pseudopotential fitted for LDA, not for this model; one atom per fixed fcc cell at a = 7.4 bohr; states with the period of the lattice. It is not the energy of solid helium and is not to be compared with experiment.

**What the two runs were.** The first used the sources of commit 0e90142, before the claim was in the certificate, so it ended with DRAFT. The second used the present files, with the claim in the certificate, and began with a new, empty log. It was made from a frozen export of commit 1521b0d. We did not edit the export during the run, and after it the source files had the committed hashes. Between them we changed

- how numbers and names are read: only plain ASCII integers, fractions and decimals are accepted, and the names of the coefficients of rho must be plain integers with one space between them;
- the defaults of `kpoint.py`, which are now the constants of `helium-40.json`, and its examples; `check.py` passes the values of its certificate, before and after;
- one `assert`, in a float estimate that the checker does not call: it is an exception now;
- the certificate: its description, and the two energies E_low and E_high, copied from the first run as printed.

No arithmetic changed. Every result field of all 1663 tasks, the two counts of (3)' and the 1661 orbits, is identical in the two logs: l, ū, the margins, the norm beyond the cutoff, both c_w² and all coefficients of the density.

**What this is worth.** The two runs had the same machine, the same versions of the libraries and the same arithmetic code. They show that the edits moved nothing and that the run repeats. They are no independent check of the program, and no proof.

**The verdicts.** The second run printed

    VERIFIED E_inf >= -1.40586310 Ry per cell
    VERIFIED E_inf <= -1.40535577 Ry per cell

and ended with exit code 0. VERIFIED means here that the claimed interval contains the enclosure computed from the log. The claim was copied from the first run, so the verdicts say no more than that the second run gave the same enclosure.

**The width**, with the projection of the last subsection. The numbers of the run, the same in both, are rounded up:

| term, Ry | projected before the run | full run |
|---|---|---|
| 4A_f | 3.68e-5 | 3.6722e-5 |
| 4τ | 4.41e-5 | 4.4002e-5 |
| 2⟨ū − l⟩ | 1.1e-6 | 1.1024e-6 |
| ½(\|rho~ − rho\| + alpha + 2B)² | 4.11e-4 | 4.2551e-4 |
| of this, alpha | 0.0187 | **0.019194** |
| of this, 2B | 0.0100 | 0.0099668 |
| of this, \|rho~ − rho\| | 1.2e-5 | 1.1813e-5, of which 1.4158e-6 beyond the cutoff |
| **width** | **5.0e-4** | **5.074e-4** |

*Where the projection was wrong.* alpha was 2.6% too low: it was a mean over 18 orbits, and the run takes the mean over all of them with their sizes as weights. It enters squared, which adds 1.5e-5 Ry to the density term. The projected terms add up to 4.93e-4 Ry, which we had rounded up to 5.0e-4; the width found is above both. 2⟨ū − l⟩ is above its rounded projection in the third digit. The other terms are at or below theirs.

**Over all 1661 orbits**, from either log. Margins are rounded down, ū, ū − l and c_w up:

| | value | where |
|---|---|---|
| smallest margin of (8) | 0.0134u | L; the next is 0.0153u at (21, 19, 19)/40 |
| highest ū, Ry | −0.083254414, at least 1.2544e-3 below U | (1, ½, 0) |
| largest ū − l, Ry | 6.63e-7 | (40, 14, 0)/40 |
| largest c_w at t = 1, for alpha | 0.6510 | Γ |
| largest c_w at t = 1.5, for B | 0.5993 | Γ |

| cost | projected before the run | first full run |
|---|---|---|
| CPU-hours, all | 3.2; 2.1 to 4.8 | 3.14 |
| CPU s for the 1661 orbits | | 11,102 |
| CPU s per orbit: mean, smallest, largest | 6.8, 4.3, 10.4 (of 18, 24 and 24 orbits) | 6.68, 4.61, 12.98 |
| CPU s for both counts of (3)' | about 200, with the sum | 195, and 9 for the potential and the sum |
| peak memory of one process, GB | 2.5 for (3)', 0.3 for an orbit | 2.46, 0.29 |
| log, MB | 33 | 33.9 |

The machine was shared. By the clock the run took 6323 s. The second run took 3.12 CPU-hours and 6418 s by the clock. In both, the slowest orbit was slower than the slowest of the 24 looked at before.

**What it rests on.** The proofs in this note, the k-grid note and the 3D note, which language models have read (the top of this note says which parts), but no person has refereed and nobody has verified formally; the code of the checker, read by language models too (above and section 7), none of which made the full run; python-flint and FLINT; and the log, which the final sum trusts.

**Versions and files.** Python 3.12.15, numpy 2.5.5, python-flint 0.9.0, FLINT 3.6.0, in both runs. The log of the second run is the one that belongs to the present files. It is not in the repository because of its size, 33,882,797 bytes. Its sha256 is

    c47975e6511cdd37531c1802ca8f02698f31685df2bbbc398aebc105659967dd

and every line of it carries the hash of the certificate and of the six source files,

    3ac72387c08e08d8ca508e93620fc80e4bdbbe6c798e77d1a7c1a54f2e569cdc

The log of the first run belongs to the old sources, those of commit 0e90142, and not to the present files; its sha256 is 033d1c79ccb4c7023a57f32edd593b28b1c72fb374ee440ff2fe9b92538190b0.

A test compares the hash in the log of the second run with the one of the files in the repository. If one of them is edited, even in a comment, the log no longer belongs to them and the test fails: then revert the edit or make the run again. Without the log, the check is the whole run:

    uv run experiments/rhfpsp/check.py run experiments/rhfpsp/certificates/helium-40.json LOG

It uses two processes for the k-points and one for (3)', and goes on where it stopped if it is started again with the same LOG.

### Compared with DFTK [tested]

All earlier tests of the energy used our own code. A wrong convention, such as a factor 2, a unit or a sign, that is in both our proof and our program would pass them. So we computed the same energy with DFTK, a plane-wave code in Julia by Herbst, Levitt and Cancès (2021)
that shares no code with ours. The runs, the error estimate and the rule for the verdict were fixed before DFTK computed any energy, and were not changed afterwards: [`PLAN.md`](../experiments/rhfpsp/dftk/PLAN.md). By the author dates of the commits the plan (12:32 UTC on 28 December 2026) came before the script (12:43) and the results (13:02); the commit dates are all 13:07:55, after a rebase. The estimate uses DFTK's numbers only.

    E_DFTK = −1.40582176 Ry per cell,   estimated error 1.7e-7 Ry.

**It lies inside the interval**, 4.13e-5 Ry above the lower end and 4.66e-4 Ry below the upper end. This is a float result with an estimated error. It proves nothing, and the enclosure does not rest on it.

**Setup.** Terms Kinetic, AtomicLocal and Hartree, two electrons, no temperature. DFTK works in Hartree, and its cutoff of 350 Ha is 700 Ry here.

- *Parameters.* We passed those of section 1. The helium entry that comes with DFTK's pseudopotential library has the same digits and no projectors. At 200 values of K from 1 to 30 bohr⁻¹ DFTK's Fourier coefficients differ from (1) by at most 1.1e-16 Ry.
- *G = 0.* DFTK sets both V_0 and the Hartree term at G = 0 to zero, as we do. So the energies and the levels can be compared without a shift.
- *Constants left out.* DFTK has both as separate terms, which we did not include. Its PspCorrection is −0.000136793 Ry, and ours in section 1 is −0.000137. Its Ewald energy is −2.478304 Ry; this note has no value of its own.

**Convergence.** Energies in Ry per cell. Grids are centred at Γ except the shifted one, which is moved by half a step in each direction.

| cutoff, Ha | 4³ grid | change | | k-grid | 300 Ha |
|---|---|---|---|---|---|
| 100 | −1.40440117 | | | 2³ | −1.39276416 |
| 150 | −1.40569521 | −1.3e-3 | | 4³ | −1.40579979 |
| 200 | −1.40579028 | −9.5e-5 | | 6³ | −1.40582168 |
| 250 | −1.40579884 | −8.6e-6 | | 6³ shifted | −1.40582164 |
| 300 | −1.40579979 | −9.6e-7 | | 8³ | −1.40582164 |
| 350 | −1.40579992 | −1.3e-7 | | **8³, 350 Ha** | **−1.40582176** |

The error estimate is the sum of the last change with the cutoff, 1.26e-7, the larger difference between the 8³ grid and the two 6³ grids, 4.5e-8, and the last change in the self-consistent iteration, 6e-15. The effects of cutoff and k-grid are additive to within 2.3e-10 Ry.

The reported energy is the sum of 3.91268673 (kinetic), −6.42089172 (local potential) and 1.10238322 (Hartree).

**Levels**, with DFTK's density of the 8³ run at 350 Ha:

| Ry | DFTK | this note |
|---|---|---|
| highest occupied level, at (1, ½, 0) | −0.0832551 | ū = −0.0832544, an upper bound for our trial density |
| second level at L | 0.635377 | 0.6354 |

The two densities differ slightly and our potential is cut off at 30 bohr⁻¹, so the first row does not test the bound. We computed these levels at the two points only and did not search for the extrema with DFTK.

**These levels lie below our intervals.** With more digits, for the lowest level at the two points where we have both:

| k, 2π/a | [l, ū] for our W, Ry | DFTK, its own W | below l by |
|---|---|---|---|
| (1, ½, 0) | [−0.083255048, −0.083254414] | −0.083255067 | 1.9e-8 |
| L | [−0.141219125, −0.141218561] | −0.141219148 | 2.3e-8 |

We noticed this only after the comparison of the energies was finished and written up. A finite cutoff in DFTK can only raise its levels, so it does not explain the sign. The operators differ, in the density and in the part of W beyond 30 bohr⁻¹, so this was not a contradiction, but it had to be tested.

**With our operator DFTK's levels lie inside [tested].** We gave DFTK the W of `kpoint.py`, made from the certificate's density by DFTK's own local and Hartree terms and cut at the same |G|. The runs, the errors and the rule were fixed before any of these levels was computed, with the discrepancy above written down as known: [`PLAN-levels.md`](../experiments/rhfpsp/dftk/PLAN-levels.md). One change came after the first levels had been seen: the residual norm that DFTK reports was 0 at one point, which is not a residual, so we compute it ourselves. That widens the allowed error by less than 2e-10 Ry and decides nothing.

| Ry | density | W beyond 30 bohr⁻¹ | cutoff, Ha | (1, ½, 0) | L | in [l, ū] |
|---|---|---|---|---|---|---|
| A, our operator | ours | no | 300 | −0.083254414622 | −0.141218561580 | yes |
| A, our operator | ours | no | 350 | −0.083254488708 | −0.141218627603 | yes |
| B | ours | yes | 350 | −0.083254488714 | −0.141218627609 | yes |
| C | DFTK's | no | 350 | −0.083255066834 | −0.141219147707 | no, below |
| D, DFTK's own | DFTK's | yes | 350 | −0.083255066839 | −0.141219147711 | no, below |

- *Same operator.* The 45,910 coefficients of W in DFTK differ from those of `kpoint.py` by at most 2.9e-17 Ry, and by 1.5e-13 Ry in sum over the whole grid. At G = 0 `kpoint.py` has W_0 = 0; DFTK has 0 up to 3e-18 Ry.
- *Errors.* The rule allows 0.8e-10 to 1.8e-10 Ry below l for the eigensolver and rounding, and above ū also the change from 300 to 350 Ha, 7.4e-8 and 6.6e-8 Ry. The levels lie in the intervals without these allowances.
- *Negative controls*, A at 350 Ha. With W_0 = −1e-6 Ry the levels lie 4.4e-7 and 5.0e-7 Ry below l. With the Hartree part times 1 + 1e-5 they lie 1.26e-5 and 1.13e-5 Ry above ū. Both fail the rule at both points, as they should.

**Which difference moves the levels**, at 350 Ha, in Ry:

| | (1, ½, 0) | L | mean | half the difference |
|---|---|---|---|---|
| density, C − A | −5.781e-7 | −5.201e-7 | −5.491e-7 | −2.9e-8 |
| W beyond 30 bohr⁻¹, B − A | −6.4e-12 | −5.7e-12 | −6.1e-12 | −4e-13 |
| both, D − A | −5.781e-7 | −5.201e-7 | −5.491e-7 | −2.9e-8 |
| left over, D − C − B + A | 1.5e-12 | 1.4e-12 | 1.5e-12 | 9e-14 |

So it is the density. The part beyond 30 bohr⁻¹ does nothing at this accuracy. The shift by the density is more than 20 times the 2e-8 above, because that was measured from the lower end of an interval 6e-7 wide, while A lies near its upper end. About 95 % of the shift is common to both points.
It does not come from G = 0, where both codes have zero. A narrow band of localised states would move almost rigidly when W changes near the atoms; that is a conjecture, from two points. We did not look into why the two densities differ. The bounds on the energy hold for any trial density, so nothing in them changes.

*Seen afterwards, not in the plan.* At 300 Ha DFTK uses as many plane waves as our trial vector (25,116 and 25,108), and its level is 4.65e-10 Ry below ū at both points. `kpoint.py` adds 4.64e-10 Ry to ū for the rounding of W, so the two values agree to about 1e-12 Ry. This tests the kinetic term, W and ū. It does not test l.

*What the two levels can show.* A level at a finite cutoff is an upper bound for the exact λ_1, up to s. So a level of DFTK inside [l, ū] supports ū directly. For l the test is weak. l lies 5.6e-7 Ry (at (1, ½, 0)) and 5.0e-7 Ry (at L) below the levels at 350 Ha,
and the interval could be moved up by that much and still pass. It could also be moved down by 7.5e-8 and 6.6e-8 Ry, the distances from these levels to ū. In particular, an l that lies above λ_1 by less than the cutoff error of DFTK's level would not be noticed. The test says nothing about the k-grid terms or the energy per cell.

**Why it lies near the lower end [estimate, made after the result].** The largest part of the width, 4.26e-4 Ry for the density, enters only the upper bound of (10). We think it is large because it is a worst-case bound; the true density error and the signs of DFTK's errors are not known. If our trial density is nearly exact, the energy should lie above the lower end by
2A_f + 2τ, which is 4.04e-5 Ry, plus at most 1.1e-6 for 2⟨ū − l⟩. DFTK's energy is 4.13e-5 above it.

**What the comparison can detect.** An error in a convention shows if it moves the energy down by more than 4.1e-5 Ry or up by more than 4.7e-4 Ry. Take the constant of −0.000137 Ry. Had DFTK included it and we not, its energy would have been
9.5e-5 Ry below the interval. The other way round, it would still have been inside, and we would not have noticed. As a negative control we gave the Hartree term a factor ½, on the 4³ grid at 300 Ha: the energy is −2.103113 Ry, 0.697 Ry below the interval. That is a gross error and says nothing about small ones.

**What it does not cover.**

- Both codes use the same published form of the pseudopotential and the same digits from CP2K. If we and DFTK misread that form in the same way, the two still agree.
- Errors in the proof or in the checker that move the bounds by less than the distances above, or that make the interval wider or narrower with DFTK's energy still inside.
- Real helium. The model is that of section 1, with no exchange and no correlation.

**Files.** DFTK 0.8.2, Julia 1.10.14, PseudoPotentialData 0.3.3. The script, its environment and all results are in [`experiments/rhfpsp/dftk`](../experiments/rhfpsp/dftk/README.md). The self-consistent runs took 17 minutes together on one thread, with 3.9 GB of memory at the peak. The merge check does not run Julia; a test applies the rules of the plan to the stored results. The two levels with our operator are in `levels.jl` and `levels.toml`, with their own plan and test.
