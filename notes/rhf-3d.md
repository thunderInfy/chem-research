# A certified total energy for a self-consistent model crystal in 3D

2026-12-28. This extends [rhf-1d.md](rhf-1d.md) to three dimensions.

Labels: **[proven]** on paper here or by a checked certificate, **[tested]** numerically, **[conjectured]** neither.

## 1. Model

Reduced Hartree–Fock (rHF: Hartree term, no exchange or correlation) in a periodic cell, energies in Ry, lengths in bohr.

- *Lattice.* fcc with cubic lattice constant a, so the cell volume is Ω = a³/4. Reciprocal vectors are written as integer triples G, all even or
  all odd, in units of 2π/a. The plane wave k+G has kinetic energy u|k+G|², u = (2π/a)². The smallest nonzero |G|² is 3.
- *Potential.* V(x) = sum_G V_G e^{iGx} with finitely many V_G, all rational, V_0 = 0.
- *Symmetry.* The group S has 12 elements: the permutations of the three coordinates, times ±1. V_G is given on one member of each orbit of S and
  copied to the rest, so V is invariant under S by construction, and real and even because −1 is in S.
- *Grid.* The Γ-centred m×m×m grid of the fcc reciprocal lattice, n = m³ points with weights 1/n. S maps it to itself.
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

Let rho be a real trial density with finitely many nonzero coefficients, invariant under S, and H_rho = −Δ + V + V_rho, where V_rho has coefficients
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

**Step 4: one k-point per orbit [proven].** For g ∈ S let (U_g f)(x) = f(g⁻¹x). U_g maps k-Bloch functions to gk-Bloch functions, and commutes with −Δ and with V + V_rho. So H_rho has the same
levels at k and at every k' with k' − gk in the reciprocal lattice. The checker works out the orbits of the grid itself, requires each to be listed exactly once, and counts its
levels as often as the orbit has points.

**Step 5: upper bound [proven].** For one k in each orbit the certificate gives an integer matrix C with N columns; the rows are the plane waves with |k+G|² ≤ Ecut_up.

- *Projector.* A = CᵀC is an integer matrix. If det A ≠ 0, checked in exact integers, then C has full column rank, and gamma_k = C A⁻¹ Cᵀ is an orthogonal projector of trace exactly N.
  No trace is read off a ball.
- *The other k-points.* For k' in the orbit of k let gamma_k' be the average of U_g gamma_k U_g⁻¹ over all g with gk ≡ k'. This is a convex combination of projectors, so
  0 ≤ gamma_k' ≤ 1 and Tr gamma_k' = N. (For k' = k this replaces the projector by its average over the g that fix k.)
- *Energy.* The averaged state has the same kinetic energy at every point of the orbit. Each point is reached by equally many g, so the density of the whole orbit is the average over S of the density of
  gamma_k, times the number of points. Hence, with w the fraction of the grid in the orbit,

      rho_gamma,G = sum_orbits 2w · (average over g ∈ S of r_gG),        r_G = sum_b (gamma_k)_{b+G, b}.

- E(gamma) = kinetic term + sum_G V_G rho_gamma,G + ½ D(rho_gamma, rho_gamma). The sums are finite and rational. Only the factors u and kappa are balls. ∎

**Width [proven].** As in 1D, (1) at the trial state gives

    E_high − E_low = ½ D(rho_gamma − rho, rho_gamma − rho)                                   (density term)
                   + (2/n) [ sum_k Tr(H_rho gamma_k) − proven bound on e_1 + … + e_M ]       (linear term)

up to rounding, and both terms are ≥ 0. Cutting off rho puts at least the removed part of rho_gamma into the density term. With a gap the lower bound loses only a quadratic
amount in rho − rho\*, if a minimiser with density rho\* exists; the argument is that of the 1D note. We have not proven existence here and do not need it. For the
related problem of a full zone, with nuclei, existence is due to Catto, Le Bris and Lions (2001), as cited by Cancès et al. (2008), Commun. Math. Phys. 281, 129,
[arXiv math-ph/0702071](https://arxiv.org/abs/math-ph/0702071) (abstract only).
