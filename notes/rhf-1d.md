# A certified total energy for a self-consistent model in 1D

2026-12-28. Code, certificates and tests: [experiments/rhf1](../experiments/rhf1/).

**Answer.** The ground-state energy of reduced Hartree–Fock (rHF: Hartree term, no exchange or correlation) in a periodic
1D cell can be enclosed completely: basis, SCF convergence and rounding. We have four certificates, of width 2.3e-24 to
1.3e-16, including one where undamped SCF does not converge and two with no gap.

**Corrections to the derivation we started from.** Both inequalities and the width identity are right. Four points changed.

1. *The width is quadratic in the density error only with a gap.* When a level at the Fermi level is partly
   filled, the lower bound can lose an amount **linear** in the density error (sections 2 and 4).
   Our scoping note said "second order" without this condition until 2026-12-28; it now states it.
2. *"Enough levels" is not a condition.* Levels missing from the certificate are bounded by the last one listed, so
   leaving some out can only loosen the bound.
3. *One projector per k is not enough without a gap.* The upper bound then needs fractional occupation. We allow gamma_k to be a
   convex combination of projectors.
4. *kappa ≥ 0 is required*, and the checker rejects anything else. The infimum need not be attained for the bounds to hold.

Labels: **[proven]** on paper here or by a checked certificate, **[tested]** numerically, **[conjectured]** neither.

## 1. Model

Cell [0, 2π), so G is an integer. n k-points k = shift + i/n with weights 1/n, N electron pairs per cell, spin factor 2.
A state is gamma = (gamma_k), with 0 ≤ gamma_k ≤ 1, finite kinetic energy and (1/n) sum_k Tr gamma_k = N. **Only the total trace is
fixed**, so electrons may move between k-points and occupations may be fractional. With rho_G = ∫ rho(x) e^{−iGx} dx over the cell,

    E(gamma) = (2/n) sum_k Tr[(−d²/dx² + V) gamma_k] + ½ D(rho_gamma, rho_gamma),
    D(f, g)  = kappa sum_{G≠0} conj(f_G) g_G / G²,        V(x) = 2 sum_{G>0} V_G cos Gx  (finitely many, V_0 = 0).

The kinetic term has no factor ½. The Hartree potential V_rho has coefficients kappa rho_G/G², that is −v'' = 2π kappa (rho − mean);
kappa = 2 gives the usual 4π. Dropping G = 0 stands for a neutral cell. E_min is the infimum of E, per cell.

## 2. Bounds and proof

Let rho be any real trial density with finitely many rational coefficients (even, in our format), and H_rho = −d²/dx² + V + V_rho.

**Identity [proven].** For every admissible gamma,

    E(gamma) = (2/n) sum_k Tr(H_rho gamma_k) − ½ D(rho, rho) + ½ D(rho_gamma − rho, rho_gamma − rho).      (1)

*Proof.* Finite kinetic energy in 1D makes rho_gamma bounded, so every term is finite. (2/n) sum_k Tr(V_rho gamma_k) = ∫ V_rho rho_gamma =
D(rho, rho_gamma). Expand the last square. ∎

**Lower bound [proven].** The last term of (1) is ≥ 0 because kappa ≥ 0. V + V_rho is bounded, so at each k H_rho has form domain H¹ and
discrete levels. Put M = nN and let e_1 ≤ e_2 ≤ … be the levels of all k together. The
occupations lie in [0, 1] and add up to M, so sum_k Tr(H_rho gamma_k) ≥ e_1 + … + e_M. Hence

    E_min ≥ (2/n)(e_1 + … + e_M) − ½ D(rho, rho).

The certificate lists l_{k,1} ≤ … ≤ l_{k,J_k} with J_k ≥ 1 and l_{k,j} ≤ lambda_j(k), each proven by
the inertia count of the [scoping note](dft-scoping.md), which covers the infinite basis. Let F = min_k l_{k,J_k}. Every unlisted level is ≥ F.
So e_1 + … + e_M is at least the sum of the M smallest numbers among the l_{k,j} < F and unlimited copies of F. ∎

**Upper bound [proven].** gamma_k = sum_i w_i C_i (C_iᵀC_i)⁻¹C_iᵀ with rational w_i ≥ 0, sum_i w_i = 1, and rational C_i of full column rank.
Each term is an orthogonal projector, so 0 ≤ gamma_k ≤ 1 exactly. The trace is the weighted rank. E(gamma) is a finite rational sum. ∎

**Width [proven].** For the gamma and rho of a certificate, (1) gives

    E_high − E_low = ½ D(rho_gamma − rho, rho_gamma − rho)                                     (density term)
                   + (2/n) [ sum_k Tr(H_rho gamma_k) − proven bound on e_1 + … + e_M ]          (linear term)

up to the rounding of the two numbers in the certificate. Both terms are ≥ 0. If gamma fills the lowest states of H_rho, the density term
measures the SCF residual, and the linear term is basis and rounding error only. **[tested]** The identity holds exactly on all
certificates when Tr(H_rho gamma) is computed separately from the matrix, in rationals.

**How fast the lower bound loses [proven, if a minimiser gamma\* exists].** Let rho\* be its density, e = rho − rho\*, |f|² = D(f, f), and let gamma_rho
fill the lowest states of H_rho. gamma\* minimises the linear problem of H_rho\*. With exact levels, (1) at gamma\* gives

    E_min − E_low ≤ ½ |e|² + |e| · |rho\* − rho_{gamma_rho}|.

With a gap the density responds smoothly to rho, the last factor is O(|e|), and the loss is quadratic. With a partly filled degenerate
level, a small e can split the level. gamma_rho then fills one side completely, the last factor does not go to zero, and the loss can be linear.

## 3. Results

All have N = 1 and four k-points (0, ¼, ½, ¾). Every enclosure is **[proven]**. Bounds are rounded outward here; the certificates have 32 decimals.

| case | V_1, V_2 | kappa | Ecut | E_low | E_high | width |
|---|---|---|---|---|---|---|
| insulator | −1, 1/5 | 1/4 | 100 | −1.45510397435728553929111 | −1.45510397435728553922186 | 7.0e-20 |
| strong | −10, 1/5 | 10 | 196 | −9.6110078522291981691546698 | −9.6110078522291981691546675 | 2.3e-24 |
| metal | 0, −1/2 | 1 | 100 | −0.02664987496294114306 | −0.02664987496294101654 | 1.3e-16 |
| pinned | −1/20, −1/2 | 1 | 100 | −0.02914563245053233766 | −0.02914563245053221024 | 1.3e-16 |

In all four the density term is below 1e-65 and the linear term is the whole width.

- *insulator*: levels 1 and 2 are 0.99 apart on this grid. SCF converges without damping.
- *strong*: SCF oscillates with mixing 1 and 0.5 and is slow with 0.1; Newton steps finish the job. The gap on the grid is 0.55.
- *metal*: V has period π, so levels 1 and 2 at k = ½ are equal and hold one pair between them. SCF diverges with mixing 1 and 0.5 and converges with 0.2.
- *pinned*: a small V_1 should open a gap, but screening cancels it almost entirely. The two levels stay equal
  and hold fractions 0.574 and 0.426. The search solves for the fraction.

**Independent check [tested].** `compare.py` shares no code: real-space differences of order 8, Fermi–Dirac occupations, a Newton solver.
No double-precision energy can fall inside enclosures this narrow, so the test is whether its distance to them shrinks at the rate its own error should:

| case | 32 points | 64 | 128 |
|---|---|---|---|
| insulator | −8.1e-9 | −3.3e-11 | +1.9e-13 |
| strong | +6.7e-9 | +2.6e-11 | +4.3e-13 |
| metal | −4.0e-8 | −1.7e-10 | −3.7e-13 |

From 32 to 64 points the factor is about 240 to 260, against 2⁸ = 256. At 128 points rounding, near 1e-13, takes over. For *pinned* the smearing dominates: +3.6e-7 at
T = 1e-3 and +3.8e-9 at T = 1e-4, as T². We found no disagreement.

## 4. Where the width comes from

Each row is a checked certificate; the trends are **[tested]**. Insulator, one knob at a time, the rest at the converged Ecut = 100 values.

| knob | value | width | density term | linear term |
|---|---|---|---|---|
| Ecut, all parts | 4 | 3.4e-3 | 1e-69 | **3.4e-3** |
| | 16 | 4.3e-7 | 6e-69 | **4.3e-7** |
| | 36 | 5.2e-11 | 4e-70 | **5.2e-11** |
| | 64 | 2.3e-15 | 1e-69 | **2.3e-15** |
| | 100 | 7.0e-20 | 3e-70 | **7.0e-20** |
| SCF iterations | 0 (rho = 0) | 5.1e-1 | **5.1e-1** | 1e-20 |
| | 2 | 1.8e-2 | **1.8e-2** | 1e-19 |
| | 4 | 6.6e-4 | **6.6e-4** | 1e-19 |
| | 8 | 1.3e-6 | **1.3e-6** | 7e-20 |
| | 16 | 1.3e-11 | **1.3e-11** | 7e-20 |
| | 24 | 1.5e-16 | **1.5e-16** | 7e-20 |
| decimals in rho | 1 | 8.2e-4 | **8.2e-4** | 1e-20 |
| | 2 | 5.0e-6 | **5.0e-6** | 2e-20 |
| | 4 | 2.1e-10 | **2.1e-10** | 4e-20 |
| | 8 | 2.2e-18 | **2.1e-18** | 7e-20 |
| | 12 | 7.0e-20 | 7e-26 | **7.0e-20** |
| decimals in C | 1 | 1.9e-2 | 1.2e-3 | **1.8e-2** |
| | 2 | 7.3e-4 | 1.6e-5 | **7.2e-4** |
| | 4 | 2.1e-7 | 5.0e-10 | **2.1e-7** |
| | 8 | 8.1e-15 | 7.2e-18 | **8.1e-15** |
| | 12 | 7.0e-20 | 4e-26 | **7.0e-20** |

Bold marks the dominant term. `split.py` prints more rows.

**Quadratic with a gap: yes.** Width / (½|rho − rho\*|²) stays between 1.03 and 1.42 in every row where the density term dominates,
while the width falls from 5e-1 to 2e-18.

**Without a gap: no.** The same rounding of rho in the *pinned* case:

| decimals in rho | width | density term | linear term | width / \|rho − rho\*\| |
|---|---|---|---|---|
| 2 | 1.1e-4 | 3.4e-6 | **1.1e-4** | 0.06 |
| 4 | 8.9e-6 | 1.5e-8 | **8.9e-6** | 0.3 |
| 6 | 8.7e-8 | 1.5e-12 | **8.7e-8** | 0.3 |
| 8 | 5.3e-10 | 3.2e-17 | **5.3e-10** | 0.2 |
| 12 | 3.4e-13 | 1.2e-23 | **3.4e-13** | 0.5 |

The width follows the first power of the error. Almost all the loss is in E_low, and it shows up in the *linear* term.

**What to do with it.**

- Read the two terms the checker prints. If the density term is larger, iterate SCF further; a bigger basis will not help. If the
  linear term is larger and there is a gap, raise Ecut or keep more digits of C; more SCF iterations will not help.
- With a gap, each correct decimal of rho or C buys about two in the energy. Without one, a decimal of rho buys only one.
- An unconverged density mainly spoils E_low: in the SCF rows at least 87 % of the loss is there.
- A small basis mainly spoils E_high: at equal Ecut its loss is 3 to 35 times that of E_low. So give the trial state the larger
  basis, where it is cheap, and the inertia counts the smaller one, where the cost is N³.
- Without a gap, a linear term that does not fall with Ecut means that rho splits the level at the Fermi level. Improve rho.

## 5. What is not covered

- **Model error.** rHF has no exchange or correlation. Nothing here says how close it is to a real material.
- **k-grid.** The grid is part of the model. The error against the full zone is not bounded here, and without a gap it may be large.
  With a gap it is bounded in [rhf-kgrid-1d.md](rhf-kgrid-1d.md).
- **1D is a toy.** About 20 plane waves suffice, and V is a finite trigonometric sum, not a nucleus.
- **Other quantities.** We enclose the energy only. Identity (1) at rho = rho\* also gives ½|rho_gamma − rho\*|² ≤ E(gamma) − E_min if a minimiser exists
  **[proven]**, so the width bounds the density error in this norm. The checker does not state this.

## 6. A 3D insulator with finitely many V_G

On a fixed k-grid with finitely many V_G the argument is the same, with |k+G|² and 1/|G|². The one step that differs is finiteness, since rho_gamma
is no longer bounded in 3D; it is proven in [rhf-3d.md](rhf-3d.md), section 3, together with a certified example and its measured cost. The estimates below
were made before that and are kept as they were. What changes is cost. Measured on this shared machine, one core, 128 bits: at N = 1000
plane waves one inertia count takes 5.0 s and one N×N Arb product 4.5 s; at N = 500, 0.9 s and 0.7 s.

The new cost is V_PQ D⁻¹ V_QP. For [band1](../experiments/band1/)'s silicon it is sparse, but V_rho has thousands of coefficients. If rho reaches
|G| ≤ 2√Ecut, as the density of a basis does, about 26N plane waves of Q are involved. Cutting the trial rho at √Ecut is allowed, since any
rho is, and leaves about 7N. band1's Python loop is too slow for this and must become a matrix product. Per k-point, for four occupied levels and one more:

| N | rho cut at √Ecut | full rho |
|---|---|---|
| 340 (band1's Ecut = 50: levels to 7e-6 Ry) | 10 s | 25 s |
| 1000 (band1's Ecut = 100: levels to 3e-10 Ry) | 3 min | 10 min |

These are core-times **[conjectured]**: 5 × (one count + 7 or 26 products), scaled as N³. They leave out building the matrices, the search and the
upper bound (an N×4 matrix per k, probably in balls instead of rationals). The accuracies are band1's for a fixed potential. Cutting rho costs
a density term, quadratic if there is a gap. On this estimate, bounds to about 1e-5 Ry on a small k-grid take minutes. Choose a system with a clear gap on the grid.

## 7. Prior art

Does anyone give fully guaranteed total energies, rounding included, for rHF or Hartree–Fock in the full space? **None found in what we read.** The
search was short, and most items below were seen only as abstracts.

| source | read | what it gives |
|---|---|---|
| Bordignon et al. (2025), [arXiv 2409.11769v2](https://arxiv.org/abs/2409.11769) | in part (nearly in full for the scoping note) | Guaranteed bounds for convex models including rHF, split into discretisation and SCF error. Numerical linear algebra error is left to future work. The reported runs use a variational value for the first empty level and a finer basis for the full space. |
| Baskerville (2026), FROST posts I–III, adambaskerville.github.io | in part | Exact rational certificates for Hartree–Fock **upper** bounds, atoms and small molecules. Post II calls a certified lower bound an open problem. |
| Janes and Rendell (2011), [doi 10.1021/ct200026t](https://doi.org/10.1021/ct200026t) | in full | Interval arithmetic for the numerical error of the Hartree–Fock energy of molecules, for given orbital coefficients in a given Gaussian basis. How well these solve the SCF problem is not considered, in their words; the basis limit is not treated. |
| Lavor et al. (2005), [doi 10.1002/qua.20588](https://doi.org/10.1002/qua.20588) | abstract only | Interval branch and bound for the Hartree–Fock problem. |
| Veeraraghavan and Mazziotti (2014), [arXiv 1308.0272](https://arxiv.org/abs/1308.0272) | abstract only | Upper and lower bounds on the Hartree–Fock energy by semidefinite programming. The abstract does not mention rounding. |
| Chaykin et al. (2016), [Optimization Online 5730](https://optimization-online.org/wp-content/uploads/2016/11/5730.pdf) | in part (first pages) | Lower bounds with all rounding errors covered, for the reduced-density-matrix relaxation, not Hartree–Fock. |
| Gallistl et al. (2024), [arXiv 2402.06311](https://arxiv.org/abs/2402.06311) | abstract only | Guaranteed lower energy bound for the Gross–Pitaevskii equation, another self-consistent model. |
| Dusson and Maday (2017); Maday and Turinici (2003) | not read; cited by Bordignon et al. (2025) | Bounds for a 1D Gross–Pitaevskii equation; asymptotic Hartree–Fock bounds. |

The lower bound is Lemma 3.1 of Bordignon et al. (2025) with an arbitrary trial density in place of the computed one. We claim no novelty.
