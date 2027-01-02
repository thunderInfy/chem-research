| Quantity | Estimate (Ry) | Estimated absolute uncertainty (Ry) | Status |
|---|---:|---:|---|
| E per primitive cell | **0.33536438** | **±0.00000002** | Self-consistent, zero temperature |
| Fermi level | **0.42810457** | **±0.0000002** | Same field, zero local and Hartree means |

The occupied region is a nearly spherical pocket well inside the first zone. This makes it practical to integrate to a numerically determined boundary and avoids a smearing extrapolation. A second calculation with linear tetrahedra agrees after grid extrapolation.

| Source | E allowance (Ry) | Fermi level allowance (Ry) |
|---|---:|---:|
| Plane-wave cutoff | 1e−9 | 3e−9 |
| k integration, including locating the Fermi surface | 1e−8 | 1e−7 |
| Smearing | 0 | 0 |
| SCF iteration | 1e−10 | 1e−10 |
| Iterative eigenproblem and roundoff | 1e−10 | 1e−10 |

These are numerical estimates, rounded outward in the totals. I allow substantially more for k integration than the internal Gauss convergence suggests, using the discrepancy with the finest separate tetrahedron extrapolation as a scale. Extra digits below show numerical changes. The estimates assume the sampled band topology persists between samples. They are not certified error bounds.

**First saved estimate.** At cutoff index 30 and orders (6,5) I got 0.335365701797 Ry and a level of 0.428105478690 Ry. The first version of this file gave 0.33537 ± 0.0001 and 0.42811 (preliminary). Raising the cutoff to 54 at that field and grid had moved E to 0.335364711465.

## Reading and derivation

I used the given $a$ as the **conventional** cubic constant and treated the input decimals as exact. I read $N=1/2$ as the trace per spin averaged over the zone. I set the zero modes of the **local** and Hartree potentials to zero. The nonlocal operator keeps its full diagonal. I found no ambiguity affecting the result.

In bohr, $a=8.10805891031933$, $W=266.514407015106$ bohr³ and $b=2\pi/a=0.774930889954785$ bohr⁻¹. The reciprocal vectors are $G=b(i,j,k)$ with even index sum. This follows by taking scalar products with the primitive vectors. The BZ has volume $2b^3=(2\pi)^3/W$. In one of 48 congruent wedges its inequalities are $k_x\ge k_y\ge k_z\ge0, k_x+k_y\le b$.

### Hamiltonian in the basis $W^{-1/2}e^{iG\cdot x}$

Put $q=k+G, q'=k+G', Q=G-G'$, using the same letter for a modulus in scalar arguments. The kinetic matrix is $q^2\delta_{GG'}$. The Coulomb part is the potential of a normalized Gaussian of variance $s^2$ in each direction (apply the Laplacian to the erf form). Multiplication of its transform by the Coulomb kernel, plus the ordinary Gaussian transform of the second term, gives the local matrix $v_Q=U(Q)/W$, where

$$
 U(Q)=2e^{-s^2 Q^2/2}\left[-4\pi/Q^2+C_1(2\pi)^{3/2}s^3\right]\quad(Q\ne0),\qquad v_0=0 .
$$

Use real Cartesian p harmonics $\sqrt{3/(4\pi)}\,x_j/|x|$. The s1 projector is the normalized 3D Gaussian of width $r=r_0$. Relative to it, s2 has an extra $|x|^2/(r^2\sqrt{15/4})$. Each p projector is the normalized Gaussian of width $t=r_1$ times $\sqrt2 x_j/t$. In a whole-space transform with negative exponential these factors use $-\Delta_q$ and $i\partial_{q_j}$, respectively. With $F_d(q)=(2\sqrt\pi d)^{3/2}e^{-d^2q^2/2}$, the transforms are

$$
 P(q)=F_r(q)\begin{pmatrix}1\\ (3-r^2q^2)/\sqrt{15/4}\end{pmatrix},\qquad
 P_{p,j}(q)=-i\sqrt2\,t q_j F_t(q).
$$

The two overlaps of a translated projector have cancelling translation phases since $Q\in L^*$. Summing the translates unfolds the cell integral, leaving one factor $1/W$ for one site per cell. Thus the nonlocal matrix in Ry is

$$
 {2\over W}\left[P(q)^T h^0 P(q')+2t^2 h^1_{11}(q\cdot q')F_t(q)F_t(q')\right].
$$

Here and in $U$ the factor 2 converts Ha to Ry. Spin enters separately. For occupied normalized eigenvectors $c$ I use weights $w$ including **both** spins, summing to 1. Then $\rho_Q=\sum w\sum_{G-G'=Q}c_G\bar c_{G'}$. All matrices are real. For a trial density $p$ add $J_Qp_Q$ to $v_Q$, with $J_Q=8\pi/(WQ^2)$ for nonzero $Q$, $J_0=0$. Define $A(p)=\frac12\sum_Q J_Q|p_Q|^2$.

### Occupation, energy and convergence of the field

Minimizing the linearized energy at fixed charge fills the lowest eigenvalues up to a common $\mu$. Write $S(p)$ for this spin-summed band energy. Expanding the positive Hartree quadratic gives, for the filling with density $\rho$,

$$
 S(p)-A(p)\ \le\ E_{\min}\ \le\ E(g_p)=S(p)-A(p)+A(\rho-p).
$$

The left inequality follows by dropping the quadratic remainder for every state before taking the infimum. This also explains why a self-consistent filling gives the global minimum. Group averaging is allowed by convexity and symmetry. At self-consistency subtract the Hartree energy once from the band sum. I monitor the lower expression and the residual quadratic. These are bounds for exact minimization and integration in the stated space. With numerical quadrature and eigensolves I use the gap as an SCF diagnostic only.

I retained all $|G|^2\le D b^2$, independent of k, and all their differences for potentials and density. I grouped differences by sorted absolute indices, retaining inequivalent orbits even at equal lengths. There is no FFT or density-grid cutoff. The eigenvector iteration minimizes the Rayleigh quotient in the span of the current vector, a residual preconditioned by $1/(q^2+0.03)$, and the previous search direction, with orthogonalization. I mix 80% of each new density into the field for the main calculation.

### Two treatments at zero temperature

1. **Integrate to the Fermi radius.** In the wedge, normalize $(1,u,uv)$ to a direction, with $0\le u,v\le1$. The solid angle is $u\,du\,dv/(1+u^2+u^2v^2)^{3/2}$. I use n-point Gauss–Legendre in each variable, multiply by $48/(4\pi)$, and normalize the angular weights to unit sum. For one occupied interval on each ray, number conservation is $\langle R^3\rangle=k_F^3=3\pi^2/W$. I start at $k_F$, equalize the first eigenvalues at the endpoints using a radial secant update with initial slope $2R$, and rescale all radii to restore volume. The common level in each update uses weights proportional to angular weight times $R^2/\epsilon_1'(R)$. The stopping spread is below $2\times10^{-11}$ Ry. For $k=xR\hat k$ use m-point Gauss–Legendre in $x\in[0,1]$ with factor $3x^2(R/k_F)^3$ in addition to angular and Gauss weights. The band scan below checks the one-interval hypothesis.

2. **Linear tetrahedra.** On a Cartesian mesh with spacing $b/L$ split each cube on its increasing diagonal by all six orders of the coordinate steps. Keep simplices in the sorted wedge and reflect. One wedge tetrahedron has spin-included weight $8/L^3$ after replication. I enumerate base corners of radius below 0.49 bohr⁻¹ and retain all their required vertices. All omitted cubes in the positive octant are outside that radius, and the largest used vertex radius was 0.53524 or less, within the insphere. Here the Fermi level comes from the volume clipped by a piecewise planar band, without fitting radii or using angular Gauss nodes.

   For four vertex energies $e_i$, put $d_i=\prod_{j\ne i}(e_j-e_i)$. Uniform integration over barycentric coordinates gives the tetrahedron average
   $$
   Q=\overline{(\mu-\epsilon)_+}=\sum_i (\mu-e_i)_+^4/(4d_i).
   $$
   This follows by successive integration of a truncated linear function over the three simplex coordinates, each integration taking a difference of antiderivatives divided by the endpoint energy difference. The occupied fraction is $\partial_\mu Q$ and the vertex occupation weights are $-\partial_{e_i}Q$. I use direct full/empty formulas and solve the total-count equation by bracketing. At unit charge the band sum is $\mu-\sum (8/L^3) Q$, also checked against the weighted vertex sum. No equal-energy denominator was needed in a cut tetrahedron.

## Numerical convergence

All energies and levels in the tables are in Ry. I use $(n,m)$ for $n^2$ wedge directions and $m$ interior radial nodes per direction. In fixed-field tables E denotes $S(p)-A(p)$. The reference field was converged at $D=64$, $(8,7)$, then transferred by matching reciprocal indices, setting missing coefficients to zero.

### Plane waves

Same reference field, same (8,7) integration. The last column is $A(\rho-p)$. The index D corresponds to a cutoff of $0.60052D$ Ry on the unshifted kinetic energy.

| D | Plane waves | E | μ | Residual quadratic |
|---:|---:|---:|---:|---:|
| 16 | 141 | 0.335552366909 | 0.428273128133 | 2.65e-7 |
| 20 | 201 | 0.335389493416 | 0.428128824758 | 2.03e-8 |
| 26 | 321 | 0.335365580619 | 0.428105817843 | 2.16e-10 |
| 30 | 369 | 0.335365436539 | 0.428105576358 | 1.29e-10 |
| 36 | 459 | 0.335365270354 | 0.428105404424 | 1.22e-10 |
| 44 | 627 | 0.335364737636 | 0.428104916157 | 4.10e-11 |
| 54 | 887 | 0.335364446462 | 0.428104629431 | 4.88e-12 |
| 64 | 1061 | 0.335364402173 | 0.428104583327 | 8.23e-22 |
| 72 | 1289 | 0.335364390551 | 0.428104570693 | 8.89e-13 |
| 82 | 1553 | 0.335364387834 | 0.428104567652 | 9.28e-13 |
| 94 | 1961 | 0.335364387405 | 0.428104567157 | 8.77e-13 |
| 106 | 2315 | 0.335364387369 | 0.428104567115 | 8.67e-13 |
| 120 | 2779 | 0.335364387364 | 0.428104567109 | 8.65e-13 |

The small step from 26 to 30 alone would have understated the remaining error. From 94 to 120 the change is about $-4.1\times10^{-11}$ in E and $-4.8\times10^{-11}$ in μ. I also checked this step on the finer grid below.

### Sharp boundary

Fixed reference field and D = 64. The first block changes angular resolution and the second changes radial resolution. At a fixed field μ is determined by the surface alone.

| n | m | E | μ |
|---:|---:|---:|---:|
| 3 | 9 | 0.3353640522709 | 0.4281031760424 |
| 4 | 9 | 0.3353644185728 | 0.4281046927865 |
| 5 | 9 | 0.3353643942822 | 0.4281045893332 |
| 6 | 9 | 0.3353643925296 | 0.4281045813587 |
| 8 | 9 | 0.3353643929467 | 0.4281045833271 |
| 10 | 9 | 0.3353643929460 | 0.4281045833283 |
| 12 | 9 | 0.3353643929459 | 0.4281045833280 |
| 16 | 9 | 0.3353643929459 | 0.4281045833280 |
| 10 | 3 | 0.3353775367908 | 0.4281045833283 |
| 10 | 4 | 0.3353659906158 | 0.4281045833283 |
| 10 | 5 | 0.3353646677187 | 0.4281045833283 |
| 10 | 6 | 0.3353644429866 | 0.4281045833283 |
| 10 | 7 | 0.3353644021725 | 0.4281045833283 |
| 10 | 8 | 0.3353643944456 | 0.4281045833283 |
| 10 | 11 | 0.3353643925912 | 0.4281045833283 |
| 10 | 14 | 0.3353643925765 | 0.4281045833283 |
| 12 | 12 | 0.3353643925793 | 0.4281045833280 |

The raw angular weight sum minus one was −6.69e−4 at n = 3, −1.13e−9 at 8 and −4.40e−14 at 12. Re-converging the density at (10,14) and D = 64 gave 0.335364392576 and 0.428104584805. This shifts μ by 1.48e−9 relative to (8,7). In that new field I varied the allowed surface energy spread.

| Allowed spread | Radius updates | Actual spread | μ |
|---:|---:|---:|---:|
| 2e−5 | 1 | 6.32e−6 | 0.428104584720 |
| 2e−8 | 2 | 4.02e−10 | 0.428104584805 |
| 2e−11 | 3 | 3.94e−15 | 0.428104584805 |
| 2e−13 | 3 | 3.94e−15 | 0.428104584805 |

The relative charge defect from the surface volume was below 3e−16 in this test.

### Self-consistency and final choices

I used D = 94 and (10,14) for the result. The reference field provided the initial guess. The table shows selected iterations before mixing.

| Iteration | E | μ | Max Fourier density defect | Residual quadratic |
|---:|---:|---:|---:|---:|
| 0 | 0.335364377808 | 0.428104567158 | 2.02e−6 | 8.78e−13 |
| 1 | 0.335364377809 | 0.428104568281 | 4.04e−7 | 3.51e−14 |
| 2 | 0.335364377809 | 0.428104568425 | 8.07e−8 | 1.40e−15 |
| 4 | 0.335364377809 | 0.428104568445 | 3.23e−9 | 2.24e−18 |
| 7 | 0.335364377809 | 0.428104568446 | 2.55e−11 | 1.41e−22 |

Checks at this last input field, including fresh eigensolves from the constant plane wave, follow. The residual limit is on the Euclidean norm for a normalized state.

| D | (n,m) | Residual limit | E | μ |
|---:|---:|---:|---:|---:|
| 94 | (10,14) | 1e−7 | 0.33536437780867 | 0.42810456844567 |
| 94 | (10,14) | 2e−11 | 0.33536437780867 | 0.42810456844567 |
| 94 | (12,16) | 1e−10 | 0.33536437780851 | 0.42810456844540 |
| 120 | (10,14) | 1e−9 | 0.33536437776767 | 0.42810456839756 |

The independently recomputed maximum interior eigenvector residual in the tightest solve was 1.84e−11 or less. The check at (12,16) left a maximum Fourier density mismatch of 2.55e−11.

### Tetrahedra versus sharp integration

To compare integrations alone, I used **D = 44 and the same reference field** in both. The sharp (10,12) calculation gave E = 0.335364728042 and μ = 0.428104916159. The tetrahedron values below are raw. The last two columns give the actual free-electron errors in **micro-Ry** on these meshes, computed separately. No free-electron correction has been applied.

| L | Wedge vertices | E | μ | $L^2(E-E_{\rm sharp})$ | Free ΔE (µRy) | Free Δμ (µRy) |
|---:|---:|---:|---:|---:|---:|---:|
| 28 | 801 | 0.335734088974 | 0.428445301675 | 0.289579 | 382.9119 | 381.6594 |
| 36 | 1540 | 0.335588228390 | 0.428311146178 | 0.289656 | 231.6586 | 230.9119 |
| 48 | 3321 | 0.335490470109 | 0.428221775311 | 0.289710 | 130.3178 | 130.7386 |
| 60 | 6102 | 0.335445208498 | 0.428179313458 | 0.289730 | 83.4041 | 83.1914 |
| 72 | 10154 | 0.335420618155 | 0.428156800247 | 0.289734 | 57.9189 | 58.0148 |
| 84 | 15656 | 0.335405792096 | 0.428142933298 | 0.289748 | 42.5539 | 42.4918 |
| 96 | 22864 | 0.335396167363 | 0.428134071659 | 0.289745 | 32.5796 | 32.5946 |

The leading interpolation error of a smooth band is quadratic in mesh spacing. Its effect on E is visible in the nearly constant fifth column. With $X_{\rm ext}=(4X_{2L}-X_L)/3$ I get

| Mesh pair | E extrapolated | μ extrapolated |
|---|---:|---:|
| 36,72 | 0.335364748077 | 0.428105351603 |
| 48,96 | 0.335364733114 | 0.428104837108 |

The last differences from sharp integration are +5.1e−9 and −7.9e−8. The level is more sensitive to how the surface cuts individual tetrahedra. The fine tetrahedron results support the estimated accuracy of the sharp calculation. The estimates in the opening table apply to sharp integration.

**Repeating the SCF in the comparison calculations.** With the (10,14) grid at D = 120, updating the field to a maximum density defect of 3.06e−11 gave E = 0.335364377768 and μ = 0.428104568397. For the following D = 44 runs I converged each integration on its own grid, using 85% mixing for tetrahedra and stopping there below a maximum density defect of 1e−8.

| Integration | E after SCF | μ after SCF |
|---|---:|---:|
| Sharp (10,12) | 0.335364728083 | 0.428104915658 |
| Tetrahedra 28 | 0.335734089493 | 0.428446182507 |
| Tetrahedra 48 | 0.335490470204 | 0.428222069219 |
| Tetrahedra 72 | 0.335420618207 | 0.428156929871 |
| Tetrahedra 96 | 0.335396167407 | 0.428134144211 |
| Tetrahedra 48,96 extrapolated | 0.335364733141 | 0.428104835875 |

The extrapolated differences from the corresponding sharp result are again about 5e−9 in E and −8e−8 in μ.

## Checks

### Coverage of the zone and solver

I checked the hypothesis about occupied bands by direct dense symmetric diagonalization for the first **two** eigenvalues, including the zone boundary. For each face point $b(1-i/N_f,i/N_f,j/N_f)$ with $0\le j\le i\le N_f/2$ I used equally spaced fractions from 0 to 1, plus the four radii 0.47, 0.48, 0.482 and 0.49. The field was transferred from D = 94. Each sampled ray had a single change of occupation at 0.428105 Ry.

| D | Face grid $N_f$ | Rays | Intervals per ray before extras | Max band 1 below radius 0.4801 | Min band 1 above radius 0.4819 | Min band 1 on face | Min band 2 anywhere sampled |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 16 | 45 | 20 | 0.42756261 | 0.42915603 | 0.48462986 | 0.50951130 |
| 54 | 6 | 10 | 8 | 0.42756169 | 0.42915509 | 0.48462874 | 0.50951006 |

The first-band solver agreed with these dense solves to within 5.5e−15 Ry through radius 0.49. The (12,16) final-field radii ran from 0.48057514 to 0.48087769 bohr⁻¹. The nearest zone face is at 0.54795889. The second band has a large margin at the sampled minimum, and each tetrahedron grid also checked all its vertices of radius at least 0.49 for emptiness.

**Error found during development.** I first tried a diagonal fixed-point update with the constant Fourier coefficient pinned to one. I used the current energy in denominators $|k+G|^2-\epsilon$ without controlling small denominators. On the initial field near the free Fermi radius the trial energy was 0.47576 Ry, close to some excited kinetic energies. The maximum residual jumped from 0.43 to 73 in one step and the iteration diverged. I discarded that attempt and used the variational update described above. None of the reported energies uses the failed iteration.

### (a) Real-space transforms

I integrated the input gamma-normalized radial functions directly with spherical Bessel functions. For the p orbital parallel to the wave vector I report the real coefficient multiplying $-i$. The factors on the radial integrals are $\sqrt{4\pi}$ for s and $\sqrt{12\pi}$ for this p. To integrate the local long-range part I separated the bare $-1/r$ analytically, adding $-4\pi/q^2$ to the radial transform of $\mathrm{erfc}(r/(\sqrt{2}\,s))/r$ plus the Gaussian, then converted to Ry. The table gives the analytic transforms before cell normalization and the largest absolute discrepancy among the four numerical comparisons.

| q (bohr⁻¹) | U | s1 | s2 | p parallel | Max discrepancy |
|---:|---:|---:|---:|---:|---:|
| 0.370000 | −199.67074702 | 3.48192444 | 5.28659042 | 2.25885265 | 2.85e−14 |
| 1.095918 | −29.98727788 | 2.75947494 | 3.52695226 | 4.52589763 | 7.11e−15 |
| 1.549862 | −14.64567723 | 2.12246692 | 2.13744193 | 4.11737975 | 3.56e−15 |
| 2.450547 | −2.97012262 | 0.96579369 | 0.18721783 | 1.73298390 | 2.67e−15 |
| 4.244471 | −0.02438846 | 0.06998889 | −0.17615090 | 0.03642228 | 1.88e−16 |
| 6.199447 | −0.00000793 | 0.00080775 | −0.00575521 | 0.00002943 | 2.45e−16 |

All three numerical radial norms squared were within 5e−16 of one.

### (b) Symmetry

For D = 20 and (4,5) I ran SCF twice. One used the wedge with 80 interior nodes and density orbits. The other explicitly solved on 3,840 nodes from all signed permutations and stored every signed difference separately, beginning with zero field. Each calculation solved its own surface on the same angular grid. Both gave E = 0.335389806666 and μ = 0.428131396247. The energy difference was zero in double precision, the level difference 7.4e−13 or less, the maximum radius difference 3.9e−12 and the maximum density coefficient difference 5.3e−12 or less.

### (c) Energy identity

D = 94, (10,14), residual limit 2e−11. Direct expectations use the output density. Its integral is 0.999999999999999.

| Term | Ry per cell |
|---|---:|
| Kinetic | 0.167758128477707 |
| Nonlocal | 0.092381791941511 |
| Local | 0.074381004112473 |
| Hartree | 0.000843453276979 |
| **Direct sum** | **0.335364377808671** |
| Occupied band sum | 0.336207831085681 |
| **Band sum less output Hartree** | **0.335364377808702** |

The 3.1e−14 difference is consistent with using a slightly different input density for the potential. The positive local expectation is possible because the mean has been removed. For example $\rho_{b(1,1,0)}=-0.03715983$ and the local coefficient there is negative.

### (d) Free electrons

Filling a sphere gives $k_F=0.480728757996560$, $\mu=k_F^2=0.231100138764915$ Ry and $E=3k_F^2/5=0.138660083258949$ Ry. Turning off every potential and passing through the surface and radial solver at (3,3), (6,5), (10,14) gave absolute E errors 2.8e−17, 8.3e−17 and 0, with zero level difference in double precision. The radial integrand is then a fourth-degree polynomial and the surface is constant, so this is a normalization check. For the tetrahedra the free band at the same vertices went through the same clipping and level solve. The errors tabulated earlier show the expected positive bias of linear interpolation of a convex parabola. The free E error after 48,96 extrapolation is about 1.6e−10 Ry in magnitude. I initially miscalculated this diagnostic in drafting the table discussion. Recomputing from the unrounded free errors (0.000130317787386 and 0.0000325795667028) caught it. It does not enter the metal calculation.

### Scope

I did not prove a global band separation theorem, bound the infinite plane-wave tail rigorously, or use interval arithmetic. The common band and matrix model is shared by the two k integrations. The tetrahedron test independently checks the surface treatment within the occupied part of the zone. I used no finite temperature, exchange, correlation, ionic energy or additive local constant.


## Appendix — complete rerun code

The following single shell block writes the Python sources and runs them sequentially. It uses only the supplied packages and standard Python. Run in a fresh subdirectory of /work. To extract the block from there use

    sed -n '/^```sh$/,/^```$/p' ../reading.md | sed '1d;$d' > run.sh
    sh run.sh

The numerical runs used one thread, with intermediate densities in pilot.npz, ref.npz and fine.npz. The script keeps a separate text log per run. The SCF print order is iteration, lower energy expression, level, first five output coefficients, maximum density change, residual quadratic, elapsed seconds. For tetrahedra the first two floats after L and iteration are the raw E and μ. The next two are diagnostics subtracting the free errors. The tables use the raw columns. In the initial convergence tests I used a single batch for some larger Gauss grids. The appendix includes the later 512-point batch limit throughout for memory control. The order of floating-point operations and final digits can vary.

```sh
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=/work/pkgs

cat > model.py <<'PY'
import numpy as np, time
from numpy import pi,sqrt,exp
a=4.2906/.529177210903
W=a**3/2
b=2*pi/a
kf=(3*pi**2/W)**(1/3)
s,C=.88550938,-1.23886713
r,t=.66110390,.85711928
h=np.array([[1.84727135,-.22540903],[-.22540903,.58200362]])
hp=.47113258
def local(q):
    return 2*(-4*pi/q**2+C*(2*pi)**1.5*s**3)*exp(-.5*(q*s)**2)
def proj(q):
    p=(2*sqrt(pi)*r)**1.5*exp(-.5*r*r*q*q)
    return p,p*(3-r*r*q*q)/sqrt(3.75),(2*sqrt(pi)*t)**1.5*exp(-.5*t*t*q*q)*sqrt(2)*t*q
def dot(x,y):
    return np.einsum('ij,ij->j',x,y)
def gauss(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return (1+x)/2,w/2
def angles(n):
    u,w=gauss(n)
    v=np.outer(u,u).ravel()
    weights=np.outer(u*w,w).ravel()
    xyz=np.array([np.ones_like(v),np.repeat(u,n),v]).T
    norm=np.linalg.norm(xyz,axis=1)
    weights*=48/(4*pi)/norm**3
    return xyz/norm[:,None],weights
class Model:
    def __init__(self,D):
        n=int(sqrt(D))
        g=np.mgrid[-n:n+1,-n:n+1,-n:n+1].reshape(3,-1).T.copy()
        d=dot(g.T,g.T)
        g=g[np.argsort(np.where((d<=D)&(d%2==0),d,D+1))[:np.sum((d<=D)&(d%2==0))]]
        self.g=g*b
        self.g2=dot(self.g.T,self.g.T)
        self.M=len(g)
        # orbit id via sorted absolute coordinates
        code=np.zeros((len(g),len(g)),np.int32)
        x,y,z=[np.abs(np.subtract.outer(x,x)).astype(np.int16) for x in g.T]
        hi=np.maximum(np.maximum(x,y),z)
        lo=np.minimum(np.minimum(x,y),z)
        B=2*n+1
        code[:]=hi.astype(np.int32)*B**2+(x+y+z-hi-lo)*B+lo
        count=np.bincount(code.ravel())
        ind=np.where(count)[0]
        self.idx=(np.cumsum(count>0,dtype=np.int32)-1)[code]
        self.reps=np.array([ind//B**2,ind//B%B,ind%B]).T
        self.mult=np.array([2**np.count_nonzero(u)*(1 if u[0]==u[2] else 3 if u[0]==u[1] or u[1]==u[2] else 6) for u in self.reps])
        q2=dot(self.reps.T,self.reps.T)*b*b
        self.v=np.r_[0.,local(sqrt(q2[1:]))/W]
        self.J=np.r_[0.,8*pi/q2[1:]/W]
        self.set(np.zeros(len(self.v)))
    def set(self,rho):
        self.rho=rho
        self.A=(self.v+self.J*rho)[self.idx]
    def operator(self,k):
        q2=self.g2[:,None]+2*self.g@k.T+dot(k.T,k.T)
        p,l,f=proj(sqrt(q2))
        scale=sqrt(2/W)
        p*=scale
        l*=scale
        f*=scale*sqrt(hp)/sqrt(q2+1e-100)
        P=[p,l]+[f*(u[:,None]+v) for u,v in zip(self.g.T,k.T)]
        def nl(c):
            u=dot(p,c)
            v=dot(l,c)
            y=p*(h[0,0]*u+h[0,1]*v)+l*(h[1,0]*u+h[1,1]*v)
            for j in P[2:]:
                y+=j*dot(j,c)
            return y
        return q2,nl
    def density(self,c,w):
        cc=(c*w)@c.T
        return np.bincount(self.idx.ravel(),cc.ravel())/self.mult
    def solve(self,k,c=None,tol=1e-9,verbose=False):
        if len(k)>512:
            es,cs=np.empty(len(k)),np.empty((self.M,len(k)))
            for ix in np.array_split(np.arange(len(k)),(len(k)+511)//512):
                sl=slice(ix[0],ix[-1]+1)
                es[sl],cs[:,sl]=self.solve(k[sl],None if c is None else c[:,sl],tol)
            return es,cs
        q2,nl=self.operator(k)
        def H(x): return self.A@x+nl(x)+q2*x
        if c is None:
            c=np.zeros_like(q2)
            c[0]=1
        y=H(c)
        inv=1/(q2+.03)
        for i in range(100):
            e=dot(c,y)
            res=y-e*c
            err=sqrt(dot(res,res).max())
            if verbose: print(i,e.min(),e.max(),err)
            if err<tol: break
            f=res*inv
            f-=dot(c,f)*c
            if i: f-=dot(p,f)*p
            f/=sqrt(dot(f,f)+1e-90)
            z=H(f)
            X=[c,f];Y=[y,z]
            if i: X+=[p]; Y+=[v]
            mat=np.stack([dot(x,j) for x in X for j in Y],axis=1).reshape(len(e),len(X),len(X))
            u=np.linalg.eigh(mat)[1][:,:,0].T
            u*=np.sign(u[0])
            j=f*u[1]; l=z*u[1]
            if i: j+=p*u[2]; l+=v*u[2]
            c=c*u[0]+j; y=y*u[0]+l
            d=dot(c,j)
            p=j-d*c;v=l-d*y
            norm=sqrt(dot(p,p)+1e-90)
            p/=norm; v/=norm
        else: raise ValueError(err)
        return e,c

spread=2e-11
def surface(m,n,R=None,tol=1e-9):
    a,w=angles(n)
    w/=w.sum()
    if R is None: R=np.full(len(w),kf)
    c=None
    slope=2*R
    for j in range(12):
        e,c=m.solve(a*R[:,None],c,tol)
        if j:
            valid=abs(R-oldR)>1e-8
            slope[valid]=(e[valid]-olde[valid])/(R[valid]-oldR[valid])
        weight=w*R**2/slope
        mu=e@weight/weight.sum()
        if np.ptp(e)<spread: return a,w,R,mu,j
        oldR,olde=R,e
        R=R+(mu-e)/slope
        R*=kf/(w@R**3)**(1/3)
    raise ValueError('surface')
def radial(m,n,l,R=None,c=None,tol=1e-9):
    a,w,R,mu,j=surface(m,n,R,tol)
    x,v=gauss(l)
    k=((R[:,None]*a)[:,None,:]*x[None,:,None]).reshape(-1,3)
    w=np.outer(w*(R/kf)**3,3*v*x*x).ravel()
    e,c=m.solve(k,c,tol)
    rho=m.density(c,w)
    T=m.J*m.mult
    E=e@w-T@m.rho**2/2
    return E,mu,rho,R,c
def scf(m,n,l,tol=1e-8,stop=1e-8,it=15):
    R=c=None
    for i in range(it):
        tick=time.time()
        E,mu,rho,R,c=radial(m,n,l,R,c,tol)
        d=rho-m.rho
        print(i,'%.12f %.12f'%(E,mu),rho[:5],abs(d).max(),.5*(m.mult*m.J)@d**2,round(time.time()-tick,2))
        if abs(d).max()<stop: break
        m.set(m.rho+.8*d)
    return E,mu,rho,R,c
def load(D,file):
    m=Model(D)
    z=np.load(file+'.npz')
    d=dict(zip(map(tuple,z['g']),z['rho']))
    m.set(np.array([d.get(tuple(u),0.) for u in m.reps]))
    return m
PY

cat > initial.py <<'PY'
from model import *
m=Model(30)
scf(m,6,5)
np.savez('pilot.npz',g=m.reps,rho=m.rho)
scf(load(54,'pilot'),6,5,it=1)
m=load(64,'pilot')
scf(m,8,7,tol=2e-10,stop=1e-10)
np.savez('ref.npz',g=m.reps,rho=m.rho)
PY

cat > cutoff.py <<'PY'
from model import *
for D in [16,20,26,30,36,44,54,64,72,82,94,106,120]:
    m=load(D,'ref')
    print('D',D,m.M,len(m.v))
    scf(m,8,7,tol=1e-9,it=1)
    del m
PY

cat > grids.py <<'PY'
from model import *
m=load(64,'ref')
for n,l in [(3,9),(4,9),(5,9),(6,9),(8,9),(10,9),(12,9),(16,9),(10,3),(10,4),(10,5),(10,6),(10,7),(10,8),(10,11),(10,14),(12,12)]:
    E,mu,rho,R,c=radial(m,n,l,tol=1e-9)
    d=rho-m.rho
    print(n,l,'%.13f %.13f'%(E,mu),max(abs(d)),.5*(m.mult*m.J)@d**2,R.min(),R.max(),angles(n)[1].sum()-1)
PY

cat > sensitivity.py <<'PY'
import model as M
from model import *
m=load(64,'ref')
scf(m,10,14,tol=2e-10,stop=6e-11)
for x in [2e-5,2e-8,2e-11,2e-13]:
    M.spread=x
    A,w,R,u,j=surface(m,10,tol=1e-10)
    print(x,j,'%.15f'%u,np.ptp(m.solve(A*R[:,None],tol=1e-10)[0]),w@R**3/kf**3-1)
PY

cat > final.py <<'PY'
from model import *
def summary(m,n,l,tol):
    tick=time.time()
    E,mu,rho,R,c=radial(m,n,l,tol=tol)
    a,w=angles(n)
    w/=w.sum()
    x,v=gauss(l)
    k=((R[:,None]*a)[:,None,:]*x[None,:,None]).reshape(-1,3)
    w=np.outer(w*(R/kf)**3,3*v*x*x).ravel()
    kin=nl=band=err=0.
    for I in np.array_split(np.arange(len(w)),8):
        q,N=m.operator(k[I])
        z=c[:,I]; y=N(z)
        kin+=w[I]@dot(z,q*z)
        nl+=w[I]@dot(z,y)
        H=q*z+y+m.A@z
        en=dot(z,H)
        band+=w[I]@en
        err=max(err,np.linalg.norm(H-z*en,axis=0).max())
    J=m.J*m.mult
    V=(m.mult*m.v)@rho
    hart=J@rho**2/2
    print(n,l,tol,'E %.14f mu %.14f'%(E,mu),'Ei',kin,nl,V,hart,'direct',kin+nl+V+hart,'sum',band,'sub',band-hart)
    print('defects',max(abs(rho-m.rho)),J@(rho-m.rho)**2/2,err,'time',time.time()-tick)
    print('radii',R.min(),R.max(),rho[0],rho[:8])
if __name__=='__main__':
    m=load(94,'ref')
    scf(m,10,14,tol=1e-10,stop=6e-11)
    np.savez('fine.npz',g=m.reps,rho=m.rho)
    summary(m,10,14,1e-7)
    summary(m,10,14,2e-11)
    summary(m,12,16,1e-10)
    del m
    m=load(120,'fine')
    summary(m,10,14,1e-9)
PY

cat > fourier.py <<'PY'
from model import *
from scipy.special import gamma,erfc,spherical_jn
from scipy.integrate import quad
def integ(f):
    return quad(f,0,np.inf,epsabs=2e-13,epsrel=2e-13,limit=250)[0]
def R(x,l,i):
    d=t if l else r
    v=l+2*i-.5
    return sqrt(2)*x**(l+2*i-2)*exp(-.5*(x/d)**2)/(d**v*sqrt(gamma(v)))
def num(q):
    v=-4*pi/q**2+4*pi*integ(lambda x:(x*erfc(x/(sqrt(2)*s))+C*x*x*exp(-.5*(x/s)**2))*spherical_jn(0,x*q))
    out=[2*v]
    for l,i in [(0,1),(0,2),(1,1)]:
        out.append(sqrt(4*pi*(2*l+1))*integ(lambda x:x*x*R(x,l,i)*spherical_jn(l,q*x)))
    return np.array(out)
np.set_printoptions(precision=12)
for q in [.37,b*sqrt(2),2*b,b*sqrt(10),b*sqrt(30),b*sqrt(64)]:
    exact=np.array([local(q),*proj(q)])
    print(q,exact,num(q)-exact)
for l,i in [(0,1),(0,2),(1,1)]:
    print('norm',l,i,integ(lambda x:(x*R(x,l,i))**2))
print(a,b,W,kf,.6*kf**2,kf**2,b/sqrt(2))
PY

cat > checks.py <<'PY'
import model as M
from model import *
from itertools import product,permutations
from scipy.linalg import eigh
def full(n):
    a,w=angles(n)
    return (np.vstack([a[:,p]*s for p in permutations(range(3)) for s in product([-1,1],repeat=3)]),np.tile(w/48,48))
def symmetry():
    D=20
    m=load(D,'ref')
    E,mu,rho,R,_=scf(m,4,5,tol=1e-10,stop=2e-10)
    lookup=dict(zip(map(tuple,m.reps),rho))
    # Label every signed Fourier vector separately.
    f=Model(D)
    g=np.rint(f.g/b).astype(int)
    diff=g[:,None,:]-g[None,:,:]
    vec,ix=np.unique(diff.reshape(-1,3),axis=0,return_inverse=True)
    f.idx=ix.reshape(f.M,f.M)
    f.mult=np.ones(len(vec))
    q=b*np.linalg.norm(vec,axis=1)
    f.v=np.zeros(len(q)); f.J=f.v.copy()
    ii=q>0
    f.v[ii]=local(q[ii])/W
    f.J[ii]=8*pi/W/q[ii]**2
    f.set(np.zeros_like(q))
    M.angles=full
    B,u,h,S,_=scf(f,4,5,tol=1e-10,stop=2e-10,it=20)
    M.angles=angles
    print('sym differences',B-E,u-mu,np.max(abs(S-np.tile(R,48))),max(abs(h-np.array([lookup[tuple(sorted(abs(v),reverse=True))] for v in vec]))))
def free():
    m=Model(16)
    m.v*=0
    m.J*=0
    m.set(m.rho)
    op=m.operator
    m.operator=lambda k:(op(k)[0],np.zeros_like)
    for n,l in [(3,3),(6,5),(10,14)]:
        E,u,rho,R,c=radial(m,n,l)
        print('free',n,l,E,u,E-.6*kf**2,u-kf**2)
def scan(D,n,l):
    m=load(D,'fine')
    def bands(v):
        Q,N=m.operator(v[None,:])
        H=m.A+np.diag(Q[:,0])+N(np.eye(m.M))
        return eigh(H,subset_by_index=(0,1),eigvals_only=True)
    face=b*np.array([(1-i/n,i/n,j/n) for i in range(n//2+1) for j in range(i+1)])
    path=face[:,None,:]*np.linspace(0,1,l+1)[None,:,None]
    extra=face[:,None,:]/np.linalg.norm(face,axis=1)[:,None,None]*np.array([.47,.48,.482,.49])[None,:,None]
    path=np.concatenate([path,extra],axis=1)
    x=np.linalg.norm(path,axis=2)
    path=np.take_along_axis(path,x.argsort(axis=1)[:,:,None],axis=1)
    x=np.sort(x)
    e=np.array([[bands(v) for v in row] for row in path])
    print('scan',D,n,l,len(face),e[:,:,1].min(),e[:,-1,0].min(),e[:,:,0][x<.4801].max(),e[:,:,0][x>.4819].min(),np.diff(e[:,:,0]<.428105,axis=1).sum(1).max())
    print('gamma face',e[0,0],e[-n//2-1,-1])
    k=path[x<=.49001]
    y,c=m.solve(k,tol=1e-9)
    print('eig discrepancy',abs(y-e[:,:,0][x<=.49001]).max())
if __name__=='__main__':
    free()
    symmetry()
    scan(30,16,20)
    scan(54,6,8)
PY

cat > tetra.py <<'PY'
from model import *
from itertools import permutations
from scipy.optimize import brentq

def mesh(n):
    L=int(.49*n/b)+1
    x,y,z=np.mgrid[:L,:L,:L]
    ids=(x>=y)&(y>=z)&((x*x+y*y+z*z)*b*b<(.49*n)**2)
    base=np.stack([x[ids],y[ids],z[ids]],axis=1)
    cells=[]
    for order in permutations(range(3)):
        offsets=np.vstack((np.zeros(3,int),np.eye(3,dtype=int)[list(order)].cumsum(axis=0)))
        verts=base[:,None,:]+offsets[None,:,:]
        cells.append(verts[(np.diff(verts,axis=2)<=0).all(axis=(1,2))])
    I=np.concatenate(cells)
    U,idx=np.unique(np.ravel_multi_index(tuple(I.transpose(2,0,1)),(L+1,)*3),return_inverse=True)
    return b/n*np.array(np.unravel_index(U,(L+1,)*3)).T,idx.reshape(-1,4)

def integrate(n,e,I):
    fac=8/n**3
    x=e[I]
    lo=x.min(1); hi=x.max(1)
    def terms(mu):
        full=hi<=mu
        cut=(lo<mu)&~full
        u=x[cut]
        diff=u[:,None,:]-u[:,:,None]
        inv=1/(diff+np.eye(4))-np.eye(4)
        d=np.prod(diff+np.eye(4),axis=2)
        delta=np.maximum(0,mu-u)
        F=delta**3/d
        Q=F*delta/4
        return full,cut,F,Q,inv
    def count(mu):
        full,cut,F,_,_=terms(mu)
        return fac*(full.sum()+F.sum())-1
    mu=brentq(count,e.min(),e.max(),xtol=1e-14)
    full,cut,F,Q,inv=terms(mu)
    B=Q[:,:,None]*inv
    w=np.zeros_like(x)
    w[full]=.25
    w[cut]=F+B.sum(1)-B.sum(2)
    w=fac*np.bincount(I.ravel(),w.ravel())
    E=mu-fac*(Q.sum()+(mu-x[full].mean(1)).sum())
    assert abs(w.sum()-1)<1e-11 and abs(w@e-E)<1e-11 and w.min()>-1e-10
    assert lo[cut].size>0
    return E,mu,w

def run(n,steps):
    tick=time.time()
    m=load(44,'ref')
    k,I=mesh(n)
    print('mesh',n,len(k),len(I),np.linalg.norm(k,axis=1).max())
    e0=dot(k.T,k.T)
    E0,mu0,_=integrate(n,e0,I)
    dE=E0-.6*kf**2; du=mu0-kf**2
    print('free',n,'%.12g %.12g'%(dE,du))
    c=None
    for step in range(steps):
        e,c=m.solve(k,c,2e-8)
        E,mu,w=integrate(n,e,I)
        assert e[e0>=.49**2].min()>mu
        T=m.mult*m.J
        E-=.5*T@m.rho**2
        d=m.density(c,w)-m.rho
        print(n,step,'%.12f %.12f %.12f %.12f'%(E,mu,E-dE,mu-du),max(abs(d)),.5*T@d**2,round(time.time()-tick,2))
        if max(abs(d))<1e-8: break
        m.set(m.rho+.85*d)

if __name__=='__main__':
    m=load(44,'ref')
    scf(m,10,12,tol=2e-9,stop=1e-9)
    for n in (28,36,48,60,72,84,96):
        run(n,8 if n in [28,48] else 1)
PY

cat > repeat.py <<'PY'
from model import *
from tetra import run
m=load(120,'fine')
scf(m,10,14,tol=1e-9,stop=5e-11)
del m
for n in (72,96):
    run(n,8)
PY

for job in initial cutoff grids sensitivity final fourier checks tetra repeat
do
    echo "Running $job"
    python3 -u "$job.py" > "$job.log"
done
```
