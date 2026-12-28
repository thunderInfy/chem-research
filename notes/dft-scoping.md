# What can be certified in electronic structure: a first step

2026-12-27. Code, certificates and tests: [experiments/band1](../experiments/band1/).

**Answer.** For one electron in a fixed periodic potential with finitely many Fourier
coefficients, every eigenvalue can be enclosed completely: discretisation, iteration and
floating point. We did it for the Mathieu operator (width 3e-40 for the lowest level) and for
silicon with the Cohen–Bergstresser potential (lowest 8 levels at Γ and X, width at most
2.6e-10 Ry). The same tool should extend to a reduced Hartree–Fock total energy. It does not
extend to LDA or GGA ground states.

**Errors found in the derivation we started from: none.** Three points need care.

1. V_0 is a constant shift. It should enter delta with its sign; using |V_0| is valid but looser.
2. The scalar delta can be replaced by a diagonal, which is tighter at no cost. We use that.
3. Counting on the infinite block needs V bounded and H_QQ − mu ≥ delta > 0 on the whole form
   domain. Both hold here because sum |V_G| is finite. It fails as written for a bare Coulomb potential.

Labels: **[proven]** on paper here or by a checked certificate, **[tested]** numerically,
**[conjectured]** neither.

## 1. The bounds and their proof

**Operator.** Fix k. On L² of the unit cell, H acts on plane waves e_G as
H e_G = |k+G|² e_G + sum_K V_K e_{G+K}, with finitely many V_K and V_{−K} = conj(V_K). (|k+G|²
carries the unit (2π/a)² for silicon.) V is a bounded real function, so H is self-adjoint on
the domain of the kinetic term, H²; its form domain is H¹. The kinetic term has compact
resolvent and V is bounded, so H has eigenvalues lambda_1 ≤ lambda_2 ≤ … → ∞, counted with
multiplicity. Let h be its form, N(mu) the number of eigenvalues below mu. By min-max, N(mu) is the
largest dimension of a subspace of H¹ on which h − mu is negative.

Let P be the span of the plane waves with |k+G|² ≤ Ecut (finite) and Q the rest.

**Upper bound [proven].** If H_PP − mu has at least j negative eigenvalues, h − mu is negative on
a j-dimensional subspace of P ⊂ H¹, so N(mu) ≥ j and lambda_j < mu.

**Lower bound [proven].**

*Step 1, the infinite block.* Write V = V_0 + V'. As an operator, |V'| ≤ sup|V'(x)| ≤ sum_{G≠0} |V_G|.
Hence, as forms on Q,

    H_QQ − mu ≥ D,   D = diag( |k+G|² + V_0 − sum_{G≠0}|V_G| − mu ),
    D > delta := Ecut + V_0 − sum_{G≠0}|V_G| − mu.

Suppose delta > 0. Then H_QQ − mu is invertible, and 0 < (H_QQ − mu)^{-1} ≤ D^{-1}.

*Step 2, the inertia statement.* Take u = p + q in H¹ and set T = (H_QQ − mu)^{-1} V_QP. V_QP p is a finite
sum of plane waves, so Tp is in the domain of H_QQ and (p, q) → (p, q + Tp) is a bijection of H¹.
Completing the square,

    h[u] − mu|u|² = <p, S p> + b[q + Tp],   S = H_PP − mu − V_PQ (H_QQ − mu)^{-1} V_QP,

where b is the form of H_QQ − mu, and b ≥ delta. If the left side is negative on a subspace,
then p cannot vanish there unless u = 0, and S is negative on its projection to P. So
N(mu) ≤ neg(S). Taking q = −Tp gives the reverse inequality. Hence N(mu) = neg(S), a finite matrix,
although Q is infinite-dimensional.

*Step 3, a computable matrix.* By step 1, S ≥ S~ := H_PP − mu − V_PQ D^{-1} V_QP, so neg(S) ≤ neg(S~). V has
finitely many coefficients, so each entry of S~ is a finite sum and involves no truncation.

*Step 4, conclusion.* If S~ has at most j − 1 negative eigenvalues, lambda_j ≥ mu. If S~ is also
nonsingular, the argument of step 2 with "≤ 0" for "< 0" gives lambda_j > mu. ∎

**Inertia [proven].** We run block LDLᵀ in exact rationals (Mathieu) or Arb balls (silicon). By
Haynsworth's additivity formula the number of negative eigenvalues is the number of negative
pivots, if every pivot has a definite sign. If a pivot ball contains zero the answer is
`UNKNOWN`. Eigenvalues are bounded by index, so degenerate levels need no special treatment:
two equal eigenvalues get the same interval.

**Search.** A float eigensolver guesses mu; the best lower mu is the fixed point
mu = lambda_j(S~(mu) + mu). A bad guess gives a rejected or wide certificate, not a wrong one.

## 2. Results

All enclosures below are **[proven]** by certificates that `check.py` accepts, given the trusted
base in the README.

**Mathieu**, −y'' + 2q cos(2x) y, k = 0, q = 1, lowest eigenvalue, 40 decimals in the certificate:

| Ecut | basis | enclosure of lambda_1 | width |
|---|---|---|---|
| 4 | 3 | [−0.45592, −0.44948] | 6.5e-3 |
| 16 | 5 | [−0.45513916, −0.45512907] | 1.1e-5 |
| 36 | 7 | −0.45513860… | 4.2e-9 |
| 64 | 9 | −0.455138604107… | 6.5e-13 |
| 100 | 11 | −0.4551386041074135… | 4.4e-17 |
| 196 | 15 | −0.45513860410741354823263317… | 3.1e-26 |
| 400 | 21 | −0.455138604107413548232633187528885866916… | 3e-40 |

We also enclosed the lowest 5 levels at k = 0, 1/2 and 1 (Ecut 400) and the lowest 8 at q = 100, k = 0
(Ecut 1600, widths 2e-29 to 1e-20). **[tested]** All agree with `scipy.special.mathieu_a/b`
(integer order) to 1e-12 (q = 1) or 1e-10 (q = 100), and k = 1/2 agrees to 1e-13 with a Hill discriminant from an ODE solver.

**Silicon**, form factors V3 = −0.21, V8 = 0.04, V11 = 0.08 Ry, a = 5.43 Å from Cohen and
Bergstresser (1966), V_0 = 0. Ecut is in units of (2π/a)² = 0.375 Ry.

| Ecut | Ry | plane waves Γ / X | largest width (Ry) | lambda_5(X) − lambda_4(Γ) (Ry) | search | check |
|---|---|---|---|---|---|---|
| 16 | 6.0 | 65 / 64 | 2.5e-2 | [0.0548, 0.0822] | < 1 s | 0.6 s |
| 30 | 11.2 | 169 / 190 | 2.6e-4 | [0.06966, 0.06977] | 1 s | 2 s |
| 50 | 18.7 | 339 / 388 | 7.0e-6 | [0.0697206, 0.0697268] | 3 s | 8 s |
| 100 | 37.5 | 1067 / 1034 | 2.6e-10 | [0.069725025569, 0.069725025816] | 27 s | 108 s |

Times are wall clock on a shared 4-core machine; the check uses 3 processes. Levels at Ecut = 100, in Ry
(last digits: lower and upper bound):

| Γ | | X | |
|---|---|---|---|
| 1 | −0.1584559621[71, 64] | 1–2 | 0.1561684669[32, 67] |
| 2–4 | 0.768598543[711, 866] | 3–4 | 0.54769344[5946, 6078] |
| 5–7 | 1.020285781[797, 898] | 5–6 | 0.838323569[435, 527] |
| 8 | 1.05446946[0031, 0224] | 7–8 | 1.65968028[8822, 9076] |

The gap between these two k-points, for this model, is 0.0697250257 Ry (about 0.9487 eV). **This is not the
band gap.** The conduction minimum need not lie at X, and nothing here bounds other k.
**[tested]** A separate float code (other origin, complex matrix, larger cutoff) falls inside
every enclosure at every Ecut.

**Whole zone.** For any 0 < ε < 1, |k+δ+G|² ≥ (1−ε)|k+G|² − (1/ε−1)|δ|², and similarly from above. So,
with v = sum|V_G|, **[proven]**

    lambda_j(k+δ) ≥ (1−ε) lambda_j(k) − ε v − (1/ε−1)|δ|².

A finite grid of certified k-points covering the irreducible zone therefore proves a whole-zone gap.
For silicon the loss is about 2.4|δ| Ry (δ in 2π/a). Our estimate is some 3·10⁴ k-points for a
0.03 Ry loss per band edge: a few CPU hours at Ecut = 30. A second-order (k·p) bound would need
far fewer. We have not implemented either. Hoang et al. (2009) prove photonic gaps with a finite grid and a perturbation argument.

## 3. What is covered

| source of error | status |
|---|---|
| Model: is this potential silicon? Form factors, lattice constant, Bohr radius, no spin-orbit, no self-consistency | **Not covered.** Inputs are exact decimals by assumption. Cohen and Bergstresser give their form factors to about 0.01 Ry, far above our widths. |
| Discretisation: finite Ecut | Covered, by step 3 |
| k-points | Covered at the listed k only |
| Iteration | Covered: no iterative result is trusted |
| Floating point | Covered: exact rationals or Arb balls; π and √2 are balls |
| Programming errors | Reduced, not excluded: short separate checker, rejection tests, independent codes |

The tests require rejection of wrong bounds, wrong index, changed form factor, lattice constant or q,
Ecut with delta ≤ 0, and an Ecut lower than the one searched at. A wrong index *inside* a
degenerate level is still a true statement and is accepted.

## 4. What already exists

**Herbst et al. (2020)**, [doi 10.1039/D0FD00048E](https://doi.org/10.1039/D0FD00048E), read as arXiv 2004.13549v2:
full text, figures not seen.
- *Assumptions:* a fixed (non-self-consistent) Hamiltonian; Cohen–Bergstresser and GTH silicon.
- *Constants:* all computable. Bauer–Fike and Kato–Temple bounds from residuals; for Cohen–Bergstresser the
  residual outside the basis is exact in a larger basis; for GTH the tails are bounded by lattice sums.
- *Sharpness:* shown only in figures, so we have no numbers to compare. Neither bound is
  always best. Kato–Temple does not apply to degenerate levels; robust treatment is left to future work.
- *Floating point:* yes, for the band energies, with interval arithmetic. Their gap lower bound assumes exact
  arithmetic inside the basis.
- *Code:* public, in DFTK.

**How ours relates.** It is the same family, and we claim no novelty. Their gap bound already uses
Haynsworth's formula with a Schur complement. They eliminate P and bound the infinite block
from below using computed eigenpairs; we eliminate Q and count on the finite matrix. That gives two-sided bounds for each
eigenvalue, including degenerate ones, with rounding included, and a certificate that can be re-checked
without an eigensolver. The cost is a dense factorisation, about N³ in high precision, where
residual bounds are much cheaper. They also cover GTH pseudopotentials and full band diagrams; we
do not. The reduction itself is the Feshbach–Schur method; Dusson et al. (2020), arXiv 2008.10871
(read in part), analyse it for plane waves, with constants that are not explicit. We do not know a source for this exact
combination, and our search was not exhaustive.

**Bordignon et al. (2025)**, arXiv 2409.11769v2: read nearly in full, figures not seen.
- *Assumptions:* the energy functional is convex in the density matrix (reduced Hartree–Fock qualifies), and there is a gap.
- *Constants:* computable, given a lower bound on the first unoccupied eigenvalue of the current linear
  Hamiltonian. The numerics use its variational value instead, which is an upper bound, so the reported
  runs are not strictly guaranteed. A finer basis stands in for the full space.
- *Sharpness* (their Tables 2 and 3): with full inversion, bound/error at the last tabulated iteration is 1.35 (1D), 3.9
  (silicon, one k-point), 1.07 (silicon, eight) and 1.02 (HF molecule); earlier in the iteration it reaches 6.8 for
  silicon and 10.8 in 1D. Cheaper guaranteed variants end near 147 in 1D, or 20 after optimising a shift. The
  cheap zeroth-order version is not guaranteed, and for HF its ratio is 0.99: below the true error.
- *Floating point:* we found no treatment; eigensolver error is left to future work. Brillouin-zone quadrature is not covered.
- *Code:* [doi 10.18419/darus-4469](https://doi.org/10.18419/darus-4469). LDA and PBE runs are shown, explicitly not guaranteed.

Other sources: Cohen and Bergstresser (1966), Phys. Rev. 141, 789 (in part; the end of our copy is cut);
Liu (2026), arXiv 2607.04247 (in part): an explicit lower bound that closes only as N⁻²;
Hoang et al. (2009), [doi 10.1007/s00033-008-8021-2](https://doi.org/10.1007/s00033-008-8021-2) (search summary only).

## 5. Next step: a self-consistent model

**Which models can be guaranteed**

| model | ground-state energy or level | why |
|---|---|---|
| fixed potential, finite V_G | yes, done here | section 1 |
| fixed potential, GTH type | yes in principle | smooth local tail and separable nonlocal part: cut them off and add the norm of what was cut |
| reduced Hartree–Fock, fixed k-grid | yes in principle | convex: any trial density gives a lower bound |
| LDA, GGA | not the ground state by this route | not convex |

**Reduced Hartree–Fock total energy.** The energy is E(γ) = Tr(h γ) + ½ D(ρ_γ, ρ_γ), D ≥ 0 being the
Hartree form. For *any* trial density ρ, D(ρ_γ − ρ, ρ_γ − ρ) ≥ 0 gives **[proven]**

    E_min ≥ (sum of the lowest occupied eigenvalues of h + V_ρ) − ½ D(ρ, ρ).

This is Lemma 3.1 of Bordignon et al. (2025) with the sign of the remainder used. With a gap, the loss is second order
in the density error, so ρ need not be converged exactly. Without one, when a degenerate level at the Fermi level is partly
filled, the loss can be linear in the density error **[tested]**: see [rhf-1d.md](rhf-1d.md), section 2 for the bound on
the loss (**[proven]** if a minimiser exists) and section 4 for the measurements. What is needed:

1. *Lower bound:* certified lower bounds on the occupied eigenvalues of one linear Hamiltonian. This is what
   section 1 supplies, and it is the ingredient their numerics approximate. If ρ comes from finitely many
   plane waves, V_ρ has finitely many coefficients.
2. *Upper bound:* the energy of one trial density matrix with exactly orthonormal orbitals, in ball
   arithmetic. All sums are finite.
3. *External potential:* finite V_G to start with; then tail bounds for a GTH potential.
4. *k-points:* a fixed grid defines the model. The error against the full zone is separate and not covered.
   Silicon is reported metallic in this model on their 8-point grid, so choose another test case. The lower
   bound itself needs no gap: use the lowest N levels over the grid.

We expect a 1D model to be short work and a 3D crystal at one k-point to be feasible at a few hundred plane
waves **[conjectured]**.

**What blocks LDA.** Exchange is concave in ρ, so a trial density no longer gives a lower bound,
and there may be several local minima. Upper bounds still work. A fixed-point (Newton–Kantorovich)
argument might prove that a self-consistent solution exists near the computed one **[conjectured]**; that
is weaker than "this is the ground state", and Herbst et al. (2020) reach the same conclusion. The exchange
potential ρ^{1/3} is also not smooth where ρ = 0 and has infinitely many Fourier coefficients.

**What blocks GGA.** All of the above, plus terms in ∇ρ/ρ^{4/3} that are badly behaved at low density, so even
a bound on the potential's Fourier tail needs a certified lower bound on ρ.

**Recommendation.** Do reduced Hartree–Fock in 1D, then a small 3D insulator at one k-point, reusing this
checker for the eigenvalue part. A whole-zone gap for silicon is a smaller side project.
