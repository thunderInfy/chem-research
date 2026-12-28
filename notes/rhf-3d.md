# A certified total energy for a self-consistent model crystal in 3D

2026-12-28. This extends [rhf-1d.md](rhf-1d.md) to three dimensions. Code, certificates and tests: [experiments/rhf3](../experiments/rhf3/).

**Answer.** Yes, this is affordable for a small insulating model. For an fcc model crystal with four electron pairs per cell, a gap of 0.31 Ry and a
2×2×2 k-grid, the ground-state energy of reduced Hartree–Fock is proven to lie in

    [1.303539239650, 1.303539252089] Ry per cell,        width 1.3e-8 = density term 1.2e-8 + linear term 1.1e-9.

The width and its terms are rounded up separately. The check takes 2.6 CPU-minutes and about 0.5 GB per process. The target width of 1e-4 is reached by a smaller certificate (5.2e-5) in 7 CPU-seconds.

**What dominates.** The two terms are of similar size when the trial density is cut off at the plane-wave cutoff of the lower bound. Neither is
SCF error: one is the cut-off of the density, the other the finite bases. Which one is larger depends on the three cutoffs, and section 5 shows how.

This is a model crystal, not silicon or any other real material, and the k-grid is part of the model. That matters here: on a 4×4×4 grid the energy
is 1.08488 Ry (width 2.7e-7), so going from one grid to the other moves it by 0.22 Ry, about a million times the wider enclosure.

Labels: **[proven]** on paper here or by a checked certificate, **[tested]** numerically, **[conjectured]** neither.

## 1. Model

Reduced Hartree–Fock (rHF: Hartree term, no exchange or correlation) in a periodic cell, energies in Ry, lengths in bohr.

- *Lattice.* fcc with cubic lattice constant a, so the cell volume is Ω = a³/4. Reciprocal vectors are written as integer triples G, all even or
  all odd, in units of 2π/a. The plane wave k+G has kinetic energy u|k+G|², u = (2π/a)². The smallest nonzero |G|² is 3.
- *Potential.* V(x) = sum_G V_G e^{iGx} with finitely many V_G, all rational, V_0 = 0.
- *Symmetry.* The group R has 12 elements: the permutations of the three coordinates, times ±1. V_G is given on one member of each orbit of R and
  copied to the rest, so V is invariant under R by construction, and real and even because −1 is in R.
- *Grid.* The Γ-centred m×m×m grid of the fcc reciprocal lattice, n = m³ points with weights 1/n. R maps it to itself.
- *States.* gamma = (gamma_k), 0 ≤ gamma_k ≤ 1 on the k-Bloch functions, finite kinetic energy, (1/n) sum_k Tr gamma_k = N electron pairs per cell. As in
  1D only the total trace is fixed.

With rho_G = ∫ rho(x) e^{−iGx} dx over the cell, so that rho = Ω⁻¹ sum_G rho_G e^{iGx},

    E(gamma) = (2/n) sum_k Tr[(−Δ + V) gamma_k] + ½ D(rho_gamma, rho_gamma),
    D(f, g)  = kappa sum_{G≠0} conj(f_G) g_G / |G|²,        kappa = 8/(π a).

*Prefactor.* In Ry the Hartree potential solves −Δv = 8π(rho − mean), so v_G = 8π rho_G / (Ω u |G|²) = kappa rho_G/|G|² with
kappa = 2a²/(πΩ) = 8/(πa), and ½∫ v rho = ½ D(rho, rho). kappa contains π, so the checker carries it as a ball.
Dropping G = 0 stands for a neutral cell. E_min is the infimum of E, per cell.

## 2. What was wrong or missing in our sketch

The [1D note](rhf-1d.md) left one step open: a density of finite kinetic energy is bounded in 1D but not in 3D. The sketch for closing it was right in
substance. Five points changed.

1. *The Hoffmann-Ostenhof inequality is not needed.* The sketch used it for sqrt(rho) ∈ H¹ and then Sobolev's inequality. Applying
   Sobolev to each orbital and adding up in L³ gives the same conclusion in one line and avoids differentiating a square root (step 1
   below). The longer route also works.
2. *The Sobolev inequality needs its lower-order term.* On a cell, ‖f‖_6 ≤ C‖∇f‖_2 fails for constants. The bound is by the full H¹ norm, so the
   electron number enters as well as the kinetic energy.
3. *Finiteness of D(rho_gamma, rho_gamma) is needed for identity (1), not for the enclosure.* If it were infinite, E(gamma) = +∞ and the lower
   bound would hold trivially; the trial state of the upper bound is a finite sum. A bounded |rho_G| does not settle it, because
   sum 1/|G|² diverges in 3D.
4. *One Schur complement per k is enough.* The sketch had one matrix product V_PQ D⁻¹ V_QP per level. Taking D at the highest level
   serves all lower ones (section 3, step 3), so each k needs one product.
5. *The symmetry reduction needs its own argument*, for the lower bound (equal spectra) and for the upper bound (the density of a trial state given
   at one k per orbit must be averaged). See steps 4 and 5.

The filling argument is independent of the dimension, as the sketch said: it uses only discrete levels and 0 ≤ gamma_k ≤ 1.

## 3. Proof

Let rho be a real trial density with finitely many nonzero coefficients, invariant under R, and H_rho = −Δ + V + V_rho, where V_rho has coefficients
kappa rho_G/|G|² (and 0 at G = 0). Nothing else is asked of rho. It may be negative, may have the wrong mean, and may be cut off anywhere.

**Step 1: the density is in L² [proven].** *If gamma is a state as above then rho_gamma ∈ L¹ ∩ L³ ⊂ L² on the cell, and D(rho_gamma, rho_gamma) < ∞.*

*Proof.* gamma_k is trace class, so gamma_k = sum_i f_i |ψ_i⟩⟨ψ_i| with f_i ∈ [0, 1], and rho_gamma = (2/n) sum_k sum_i f_i |ψ_i|². The cell Y is a parallelepiped, which has the
cone property, so H¹(Y) ⊂ L⁶(Y) with ‖ψ‖_6² ≤ C_Y (‖∇ψ‖_2² + ‖ψ‖_2²) (Lieb and Loss, *Analysis*, 2nd ed., Theorem 8.8). By the triangle inequality in L³,

    ‖rho_gamma‖_3 ≤ (2/n) sum_k sum_i f_i ‖ψ_i‖_6² ≤ C_Y (T + 2N),        T = (2/n) sum_k Tr(−Δ gamma_k) < ∞.

Also ‖rho_gamma‖_1 = 2N, and Hölder gives ‖rho‖_2 ≤ ‖rho‖_1^{1/4} ‖rho‖_3^{3/4}. By Parseval sum_G |rho_G|² = Ω ‖rho‖_2², and |G|² ≥ 3 for G ≠ 0, so
D(rho_gamma, rho_gamma) ≤ (kappa Ω/3) ‖rho_gamma‖_2² < ∞. ∎

*The longer route.* |∇rho_gamma|² ≤ 4 rho_gamma · (2/n) sum f_i |∇ψ_i|² by Cauchy–Schwarz, so ∇sqrt(rho_gamma) is in L² (Hoffmann-Ostenhof and Hoffmann-Ostenhof
(1977), Phys. Rev. A 16, 1782), and Sobolev for sqrt(rho_gamma) gives rho_gamma ∈ L³ again. For infinite sums and at zeros of rho_gamma one works with
sqrt(rho_gamma + ε²) and takes a limit.

**Step 2: identity and lower bound [proven].** For every state gamma,

    E(gamma) = (2/n) sum_k Tr(H_rho gamma_k) − ½ D(rho, rho) + ½ D(rho_gamma − rho, rho_gamma − rho).      (1)

*Proof.* V and V_rho are finite trigonometric sums, hence bounded, and gamma_k is trace class with finite kinetic energy. So Tr(H_rho gamma_k) is finite, and
(2/n) sum_k Tr(V_rho gamma_k) = ∫ V_rho rho_gamma = D(rho, rho_gamma), a finite sum. D is a positive semidefinite form that is finite on rho (finite sum) and on rho_gamma (step 1),
so the last square can be expanded. ∎

The last term of (1) is ≥ 0. H_rho has form domain H¹ and discrete levels at each k, since its potential is bounded. The filling argument of the 1D note applies
word for word. With M = nN and e_1 ≤ e_2 ≤ … the levels of all grid points together,

    E_min ≥ (2/n)(e_1 + … + e_M) − ½ D(rho, rho).                                                         (2)

If a certificate lists l_{k,1} ≤ … ≤ l_{k,J_k} with J_k ≥ 1 and l_{k,j} ≤ lambda_j(k), and F = min_k l_{k,J_k}, then e_1 + … + e_M is at least the sum of the M smallest among the
l_{k,j} < F and unlimited copies of F.

**Step 3: all levels at one k from one matrix [proven].** Fix k. Let P be the plane waves with |k+G|² ≤ Ecut, Q the rest, W = (H_rho)_PQ, s = sum_G |V_G + (V_rho)_G|, and
m a number with δ = u·Ecut − s − m > 0. Let D be diagonal on Q with entries u|k+G|² − s − m, and

    S = (H_rho)_PP − W D⁻¹ Wᵀ.

*For every mu ≤ m, H_rho has at most as many levels below mu as S has eigenvalues below mu.* So lambda_j(k) ≥ mu whenever S − mu is nonsingular and has at most j−1 negative eigenvalues.

*Proof.* A potential with absolutely summable coefficients has norm at most s, so on Q, for mu ≤ m, (H_rho)_QQ − mu ≥ (H_rho)_QQ − m ≥ D ≥ δ > 0. By the splitting used in the
[scoping note](dft-scoping.md) (section 1), which holds on the form domain, H_rho − mu has as many negative directions as the finite matrix (H_rho)_PP − mu − W((H_rho)_QQ − mu)⁻¹Wᵀ. Inversion reverses the order of positive
operators, so W((H_rho)_QQ − mu)⁻¹Wᵀ ≤ W D⁻¹ Wᵀ, and that matrix is ≥ S − mu. A larger matrix has no more negative eigenvalues. ∎

W has finitely many nonzero columns because V + V_rho has finitely many coefficients, so S is a finite computation. S does not depend on mu, so further levels at the same k cost one inertia count each. The price is that D is
taken at m instead of mu, which makes the bounds on the lower levels slightly weaker.

**Step 4: one k-point per orbit [proven].** For g ∈ R let (U_g f)(x) = f(g⁻¹x). U_g maps k-Bloch functions to gk-Bloch functions, and commutes with −Δ and with V + V_rho. So H_rho has the same
levels at k and at every k' with k' − gk in the reciprocal lattice. The checker works out the orbits of the grid itself, requires each to be listed exactly once, and counts its
levels as often as the orbit has points.

**Step 5: upper bound [proven].** For one k in each orbit the certificate gives an integer matrix C with N columns; the rows are the plane waves with |k+G|² ≤ Ecut_up.

- *Projector.* A = CᵀC is an integer matrix. If det A ≠ 0, checked in exact integers, then C has full column rank, and gamma_k = C A⁻¹ Cᵀ is an orthogonal projector of trace exactly N.
  No trace is read off a ball.
- *The other k-points.* For k' in the orbit of k let gamma_k' be the average of U_g gamma_k U_g⁻¹ over all g with gk ≡ k'. This is a convex combination of projectors, so
  0 ≤ gamma_k' ≤ 1 and Tr gamma_k' = N. (For k' = k this replaces the projector by its average over the g that fix k.)
- *Energy.* The averaged state has the same kinetic energy at every point of the orbit. Each point is reached by equally many g, so the density of the whole orbit is the average over R of the density of
  gamma_k, times the number of points. Hence, with w the fraction of the grid in the orbit,

      rho_gamma,G = sum_orbits 2w · (average over g ∈ R of r_gG),        r_G = sum_b (gamma_k)_{b+G, b}.

- E(gamma) = kinetic term + sum_G V_G rho_gamma,G + ½ D(rho_gamma, rho_gamma). The sums are finite and rational. Only the factors u and kappa are balls. ∎

**Width [proven].** As in 1D, (1) at the trial state gives

    E_high − E_low = ½ D(rho_gamma − rho, rho_gamma − rho)                                   (density term)
                   + (2/n) [ sum_k Tr(H_rho gamma_k) − proven bound on e_1 + … + e_M ]       (linear term)

up to rounding, and both terms are ≥ 0. Cutting off rho puts at least the removed part of rho_gamma into the density term. With a gap the lower bound loses only a quadratic
amount in rho − rho\*, if a minimiser with density rho\* exists; the argument is that of the 1D note. We have not proven existence here and do not need it. For the
related problem of a full zone, with nuclei, existence is due to Catto, Le Bris and Lions (2001), as cited by Cancès et al. (2008), Commun. Math. Phys. 281, 129,
[arXiv math-ph/0702071](https://arxiv.org/abs/math-ph/0702071) (abstract only).

## 4. Results

**Model.** a = 8 bohr, N = 4 pairs per cell, and seven rational coefficients (Ry), one per orbit of R:

| G | 111 | 11−1 | 220 | 2−20 | 311 | 31−1 | 3−1−1 |
|---|---|---|---|---|---|---|---|
| V_G | 3/5 | −3/5 | −1/10 | 1/10 | −1/10 | −1/10 | 1/10 |

We chose the values for a clear gap. They are not fitted to anything. On the 2×2×2 grid (4 orbits, of 1, 3, 3 and 1 points) the gap between levels 4 and 5 is 0.314 Ry **[tested]**.

Every enclosure is **[proven]**, by the proof above and a checked certificate. Cutoffs are values of |k+G|² or |G|² in units of (2π/a)². Bounds are in Ry per cell.

| certificate | k-grid | Ecut, lower bound | rho cut at | Ecut, trial state | E_low | E_high | width | density term | linear term |
|---|---|---|---|---|---|---|---|---|---|
| `small` | 2×2×2 | 40 | 40 | 50 | 1.303498947258 | 1.303550500355 | 5.2e-5 | 1.6e-5 | 3.7e-5 |
| `full` | 2×2×2 | 80 | 80 | 100 | 1.303539239650 | 1.303539252089 | 1.3e-8 | 1.2e-8 | 1.1e-9 |
| `grid4` | 4×4×4 | 60 | 60 | 70 | 1.084876721823 | 1.084876987384 | 2.7e-7 | 8.6e-8 | 1.8e-7 |

`uv run experiments/rhf3/check.py experiments/rhf3/certificates/full.json` prints the row for `full`, and likewise for the others. The lower Ecut fixes the size of the matrix S:
749 plane waves in P and up to 5236 in Q at Γ for Ecut = 80.

**Cost.** Two worker processes on a shared machine with 4 cores. The load was 7 to 10 for `full` and lower for the others, so `full` is pessimistic.

| certificate | make: wall / CPU | check: wall / CPU | peak memory of the largest process |
|---|---|---|---|
| `small` | 9 s / 17 s | 4 s / 7 s | 162 MB (make), 129 MB (check) |
| `full` | 297 s / 204 s | 230 s / 153 s | 538 MB (make), 510 MB (check) |
| `grid4` | 105 s / 189 s | 67 s / 123 s | 330 MB (make), 297 MB (check) |

`grid4` has 64 points in 13 orbits, a gap of 0.329 Ry on the grid **[tested]**, and costs 9 CPU-seconds per orbit at Ecut 60.
`full` costs about 38 CPU-seconds per k-point to check. The [1D note](rhf-1d.md) (section 6) had guessed 3 minutes at N = 1000. One matrix product per k instead of five accounts for
much of the difference.

**Independent check [tested].** `compare.py` shares no code with the search or the checker: differences of order 8 in real space, the cubic cell with
16 pairs, and the two k-points of that cell onto which the grid folds.

| points per a | energy (Ry per cell) | extrapolated as h⁸ from the last two |
|---|---|---|
| 16 | 1.303035914 | |
| 20 | 1.303439070 | 1.303520343 |
| 24 | 1.303513544 | 1.303536113 |
| 28 | 1.303531291 | 1.303538587 |

The energies rise towards the certified interval. The last extrapolated value is 6.5e-7 below it, the one before 3.1e-6, so the successive
extrapolations are still moving by more than their distance to the interval. This supports the enclosure to about 1e-6 Ry and cannot test
anything finer. The gap agrees (0.314).

## 5. Where the width comes from

`uv run experiments/rhf3/split.py` prints these tables. The trends are **[tested]**. Bold marks the larger term. The bounds in this
section come from the checker's own functions, but the certificates are not kept.

*Lower bound: Ecut and the cutoff of rho together, trial state at 80.*

| Ecut = rho cut | width | density term | linear term |
|---|---|---|---|
| 20 | 2.5e-2 | 4.2e-4 | **2.5e-2** |
| 30 | 5.3e-4 | **2.9e-4** | 2.4e-4 |
| 40 | 4.0e-5 | 1.6e-5 | **2.4e-5** |
| 50 | 4.1e-6 | 1.4e-6 | **2.7e-6** |
| 60 | 2.1e-7 | 1.0e-7 | **1.1e-7** |

*Cutoff of rho alone, lower Ecut 40, trial state at 80.*

| rho cut | width | density term | linear term |
|---|---|---|---|
| 11 (the shells of V) | 7.9e-2 | **7.1e-2** | 7.9e-3 |
| 20 | 4.5e-4 | **4.2e-4** | 3.5e-5 |
| 30 | 3.2e-4 | **2.9e-4** | 3.4e-5 |
| 40 | 4.0e-5 | 1.6e-5 | **2.4e-5** |
| 60 | 2.4e-5 | 1.0e-7 | **2.4e-5** |
| 80 | 2.4e-5 | 1.1e-8 | **2.4e-5** |

*Ecut of the trial state alone, lower Ecut and rho cut at 60.*

| trial Ecut | width | density term | linear term |
|---|---|---|---|
| 20 | 2.4e-2 | 3.4e-4 | **2.4e-2** |
| 30 | 4.6e-4 | 2.5e-6 | **4.5e-4** |
| 40 | 7.5e-5 | 3.4e-7 | **7.5e-5** |
| 50 | 1.1e-5 | 7.8e-8 | **1.1e-5** |
| 60 | 7.3e-7 | 9.3e-8 | **6.3e-7** |

- *The density term is the cut-off of rho.* It falls by six orders of magnitude when only that cutoff goes from 11 to 80. So it is not SCF residual, unlike in most
  of the 1D rows.
- *The linear term is the two bases.* It stops falling at 2.4e-5 when only rho improves.
- *The width of `full` is the cut-off of rho at 80.* In a floating-point estimate, raising that cutoff to 120 brings the loss of the lower bound from 1.2e-8 to 8e-10
  **[tested]**. We did not certify that case. It makes Q larger, and the product W D⁻¹ Wᵀ with it.
- *What limits a narrower width is the lower bound*, whose cost grows as the cube of the number of plane waves. The trial state needs only products with N columns, so
  its Ecut should be the larger one.

## 6. What is not covered

- **Model error.** rHF has no exchange or correlation, and the potential is made up. Nothing here is about a real material.
- **k-grid.** The grid is part of the model. We do not bound the distance to the full Brillouin zone. It is
  large here: the 2×2×2 and 4×4×4 energies are proven to differ by 0.2187 Ry, and we have not looked at finer grids.
  [rhf-kgrid-3d.md](rhf-kgrid-3d.md) proves such a bound, and [`experiments/rhf3k`](../experiments/rhf3k/) certifies it for a
  different crystal, chosen because it is easy. For the crystal of this note it would cost about 24 CPU-hours (estimate).
- **Real potentials.** V has finitely many coefficients. An ionic local potential has infinitely many and needs a bound on its tail; a nonlocal one needs more.
- **Metals.** The bounds hold without a gap, but the width is then linear in the density error (1D note), and our trial states have a fixed number of filled levels per k,
  so they would not be tight.
- **Size.** Four pairs, one cell shape. We have not tried a larger cell. The N³ cost per k-point suggests that ten times the plane waves costs a thousand times as much
  **[conjectured]**.
- **Existence and uniqueness of a minimiser** on the grid. The bounds are on the infimum.
- **Exchange–correlation.** Identity (1) uses that the Hartree term is a positive quadratic form. LDA exchange–correlation is not convex, so this lower bound does not carry over.

## 7. Prior art

Does anyone give total energies for a periodic self-consistent model with rounding included? **None found in what we read.** The search was that of the
1D note (section 7), and we did not repeat it for 3D.

| source | read | what it gives |
|---|---|---|
| Bordignon et al. (2025), [arXiv 2409.11769v2](https://arxiv.org/abs/2409.11769), [doi 10.1137/25M1735676](https://doi.org/10.1137/25M1735676) | in part | Guaranteed bounds for convex models, with an rHF silicon crystal in plane waves as a test, split into discretisation and SCF error. Rounding is left to future work. |
| Lieb and Loss, *Analysis*, 2nd ed., Theorem 8.8 | contents page only | The Sobolev inequality of step 1. We quote it from memory. It is a standard result. |
| Hoffmann-Ostenhof and Hoffmann-Ostenhof (1977), Phys. Rev. A 16, 1782 | not read | The bound on ∇sqrt(rho). Not used in the proof. |

The lower bound is Lemma 3.1 of Bordignon et al. (2025) with an arbitrary trial density. What we add is the outward rounding and a
separate checker. We claim no novelty.
