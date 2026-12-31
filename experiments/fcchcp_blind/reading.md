| Quantity | Estimate | Empirical uncertainty | Interval from inequalities (proved on paper + floats) |
|:---|---:|---:|:---|
| E fcc, Ry/cell | −1.405821786799 | 0.000000010 | [−1.4058217878, −1.4058217866] |
| E hcp, Ry/cell | −2.811858437634 | 0.000000020 | [−2.8118584398, −2.8118584375] |
| I fcc, Ha/cell | −1.239151911922649 | 1e−12 | Ewald, analytic tail + floats |
| I hcp, Ha/cell | −2.478205632830357 | 1e−12 | Ewald, analytic tail + floats |
| e fcc, Ry/atom | −3.884125610644 | 0.000000011 | [−3.8841256117, −3.8841256104] |
| e hcp, Ry/atom | −3.884134851647 | 0.000000011 | [−3.8841348528, −3.8841348515] |
| d, micro-Ry/atom | **+9.24100** | **0.020** | **[+9.2399, +9.2423]** |

## Verdict

**Hcp is lower. I get d > 0 proved apart from floating-point errors.** The electronic contribution to d is about +107.432 micro-Ry, the ionic one −98.191. I used both pairs of bounds. There is no interval arithmetic claim. The all-k part uses polynomial trial orbitals, exact-degree quadrature, a bound between nodes, and a separate exclusion of extra low bands. It does not rely on an extrapolation of the SCF results.

My reading of the ion prescription is a charge +2 at each atom, with a factor Z² = 4 multiplying the unit-charge point-lattice Ewald expression. I use the unnormalized integral convention for the density's Fourier transform and the series coefficient convention for V in the question. The zero mode of each potential is zero. I take a spin pair to be one occupied spatial orbital. I impose the occupation constraint only on the mean.

## 1. Estimate

Rows of A are direct vectors, rows of B in the code are 2π A⁻ᵀ. A plane wave is normalized by W⁻¹ᐟ². For arrays on nonzero reciprocal vectors put

\[
 h_G=8\pi/(W|G|^2),\quad \|s\|_h^2=\sum h_G|s_G|^2.
\]

For a normalized coefficient column u the G harmonic of the orbital density is \(\sum_P u_{P+G}\overline{u_P}\). I multiply by twice the occupation and sum with k weights. The matrix entries of the frozen Hamiltonian are \(\delta_{PQ}|P+k|^2+v_{P-Q}\), so the potential action is convolution. I used FFT multiplication, real reciprocal coefficients (inversion-centered cells), a block Davidson iteration with diagonal preconditioning and residual mixing in the h norm. I occupied the first n orbitals in making the estimate. Grid energies use twice the occupied band sum minus half the h norm squared of the input density. The orbital test is RMS residual in the inverse kinetic-plus-one norm. D grids denote the first two FFT lengths, with third length near D times the ratio of direct vector lengths. K and Q are radii in inverse bohr for orbitals (|G+k|) and potential (|G|). The FFTs in the **estimate** can have wraparound. The bounds use larger, alias-free convolutions. I weighted complete Γ-centered reciprocal grids by symmetry orbits.

At (K,D,Q) = (30,60,34) the SCF calculations on 8³ and 8×8×5 gave −1.4058217867895 and −2.8118584346565. I froze their input densities and varied the quadrature and radii. This uses stationarity of the band-sum functional for efficiency. The following are samples in Ry/cell.

|m (hcp vertical count)|fcc 26,48,28|hcp 26,48,28|
|---|---:|---:|
|4 (3)|−1.4057999092513|−2.8118352899781|
|6 (4)|−1.4058217971173|−2.8118583557652|
|8 (5)|−1.4058217514627|−2.8118583647735|
|10 (6)|−1.4058217507445|−2.8118583662599|
|12 (8)|−1.4058217507373|−2.8118583663600|

|K,D,Q at m=4, hcp vertical 3|fcc|hcp|
|---|---:|---:|
|20,40,23|−1.4057901129012|−2.8118157116020|
|24,48,27|−1.4057997061938|−2.8118348833446|
|30,60,34|−1.4057999445955|−2.8118353598173|
|35,64,37|−1.4057999453089|−2.8118353612440|
|40,72,41|−1.4057999453131|−2.8118353612525|

At fixed K=26 on these coarse grids I also separated the two FFT parameters. Increasing D from 48 to 60 at Q=28 changed E by +2e−13 and +6.59e−10 Ry/cell. Then increasing Q to 34 at D=60 changed it by −2.29e−10 and −4.38e−10 respectively.

I took the m=12 energies plus the 40 minus 26 change at m=4. Allowances in micro-Ry/atom per material are 0.005 for basis/FFT (including transferring this correction), 0.004 for k integration, 0.001 for iteration, hence about 0.010, 0.008, 0.002 respectively in d by addition. These are empirical, deliberately larger than the last changes. For example, comparing the 6³ and 6×6×4 SCF calculations at 24,48,27 and 38,72,40 gave changes of −0.2393084 and −0.2394215 micro-Ry per atom, close to −0.2391193 and −0.2389540 on the coarse frozen grids. At m=8 final input-output h norms were 4.31e−7 and 1.05e−8. A second run using tolerance 2e−8 checks solver noise. In contrast, sampling an additional band at m=4 gives minima about 0.635 and 0.673 Ry but cannot establish the required gap.

### Ions

With splitting parameter u, I used

\[
 I/Z^2=\tfrac12\sum_{Rij}'\mathrm{erfc}(u r_{Rij})/r_{Rij}
 +\frac{2\pi}W\sum_{G\ne0}
 e^{-|G|^2/(4u^2)}|\sum_j e^{iG t_j}|^2/|G|^2
 -nu/\sqrt\pi-\pi n^2/(2Wu^2).
\]

Here r is the length of R plus the difference of atom positions. The prime drops self terms. Splitting the Coulomb kernel by adding and subtracting a normalized Gaussian of density proportional to exp(−u²r²) gives the erfc term and the displayed Gaussian Fourier factor. Removing its self potential 2u/√π with the half factor gives the first subtraction. The mean of the short kernel is π/(Wu²) by radial integration, giving the second subtraction for the background. At u=0.4, 0.55 and 0.7 both primitive energies agreed to 1e−15 between index box radii 14 and 18. At 0.7 and radius 6 hcp was still off by 8.43e−8. For the reported values use u=0.55 and radius 18. A max-index shell j has 24j²+2 points. For both primitive cells the distances are ≥3.7j−8 and reciprocal lengths ≥0.73j by singular values. Using erfc(x) ≤ exp(−x²) for x≥0, structure amplitude ≤n and these distances in both displayed sums gives tails <1e−60 (start at j=19, subsequent term ratios <0.001). The stated uncertainty is for floating point.

## 2. Bounds for the electronic problem

### Linearization and filling

Write s for any fixed real reference density of matching total charge, specified by a **finite** Fourier list. Positivity of s isn't needed. Let V₀ be the external potential truncated to that same list, τ a bound on the sum of the absolute omitted series coefficients, and

\[
 H(k)=(-i\nabla+k)^2+v,\qquad v_G=(V_0)_G+h_Gs_G,\quad v_0=0.
\]

For finite kinetic energy, expansion of the square gives exactly
\[
 E(g)=2\langle\mathrm{Tr}\ H(k) g_k\rangle
 -\tfrac12\|s\|_h^2+\tfrac12\|\rho-s\|_h^2
 +\int (V-V_0)\rho.
\]
The last term is bounded in absolute value by 2nτ using positivity and the **mean** trace. Divergent positive energies cannot improve the infimum. These finite potentials are bounded, and each fiber has compact resolvent by the diagonal kinetic spectrum and bounded perturbation.

I establish two facts everywhere for this frozen H. Its (n+1)st eigenvalue is ≥β=0.05, and the n-dimensional trial subspace has largest Ritz value ≤−0.08. By min-max exactly n eigenvalues are below zero. In the eigenbasis diagonal occupations are between zero and one. The least possible linear term fills precisely the negative spectrum, a measurable choice with mean trace n. Even dropping the charge constraint after controlling the omitted potential cannot reduce this linear term. No indirect-gap assumption about the actual self-consistent potential is needed.

For a trial isometry Y, put A=β−H and D=Y*AY ≥0.13 I. If Λ is the diagonal of the n positive eigenvalues of A and X the corresponding rows of Y in its eigenbasis, then
\[
 0<D\le X^*\Lambda X,\qquad Y^*A^2Y\ge X^*\Lambda^2 X.
\]
Here X must be invertible. Invert the first inequality and use positivity in the trace of the product to get
\[
 \mathrm{Tr}\Lambda\le \mathrm{Tr}(D^{-1}Y^* A^2Y)
 =\mathrm{Tr}D+\mathrm{Tr}\big[D^{-1}Y^*H(1-YY^*)HY\big].
\]
Thus the excess trial trace over the true occupied sum is between zero and the squared Frobenius norm of the projected residual divided by 0.13. This step will use the **full** operator acting on finite vectors.

### Geometry and symmetry

I work on closed wedges, ignoring choices on measure-zero seams. For fcc in units 2π/7.4 the reciprocal indices have like parity. Order x≥y≥z≥0 by signed permutations. The wedge is x≤1, x+y+z≤3/2. These restrictions follow from the nearest even axial and odd diagonal points. Its volume times 48 equals the reciprocal volume (4 in these units), so they suffice. With O the origin and

\[
 X=(1,0,0),\ W=(1,1/2,0),\ L=(1/2,1/2,1/2),\
 K=(3/4,3/4,0),\ U=(1,1/4,1/4),
\]

cone the two outside faces to O. The tetrahedra OLKW, OLUW and OXUW have weights 3/8, 3/8, 1/4. For hcp the planar reciprocal generators in units 2π/a are (1,1/√3),(0,2/√3). The nearest six bisectors form a hexagon of the reciprocal area. Use the triangle O, (1/2,1/√12), (2/3,0) times the vertical interval [0,π/c] in physical units, by the twelve planar operations and vertical reflection.

Every rotation/reflection so used preserves the atom set up to translation. In integer reciprocal row notation g maps to gS. For hcp St₁ in fractional coordinates equals ±t₁ modulo integers, possibly with an extra half vertical translation. Indeed the basal rotation and interchange generators in the code take the basal part to ± itself modulo integers, and the vertical sign is independent. The extra translation contributes (−1) to odd vertical harmonics. The two sites transform together. This proves covariance by plane-wave permutation and phases, also for s chosen by this group average. For exact definitions project s onto the group symmetry once more after reading the stored numbers. The measured change is negligible. Use these images of the trial spaces on the rest of the zone. The density of the trial state is the symmetry average of the wedge density with the same translation signs. This construction allows discontinuities of the trial spaces.

### Excluding further occupied bands on the infinite basis

All momenta in the following test are Cartesian. Let
\[
 x_G^0=|G|^2+2\min_{k\ \text{wedge vertex}}G\cdot k.
\]
Then kinetic energy is at least this everywhere. Keep indices P with x⁰<64 and call the rest Q. Searching |G|≤10 suffices since |k|<1. With b=∑|v_G|, the Q block of H−β is ≥(64−b−β)I. Completing the square in Q shows the P Schur complement is bounded below by
\[
 \mathrm{diag}(|G+k|^2-\beta)+v_{PP}
 -\frac{(v^2)_{PP}-v_{PP}^2}{64-b-\beta}.
\]
Indeed the numerator is the Gram matrix of QvP, exactly including **all** eliminated modes. The same completion proves positivity of the whole block if this lower test is positive.

On P split again at x⁰=6.25, calling the smaller set J. On the other indices replace the kinetic diagonal by x⁰. Cholesky tests positivity of that middle block, which is eliminated by another completion of squares. On J add 0.5 TT* where the columns are cos(G·t₁) and, for hcp, sin(G·t₁). The added operator extended by zero has rank ≤n. Hence positivity of this last matrix implies λₙ₊₁≥β by restricting to the kernel of the added operator and using min-max. This argument works for complex states too.

The last matrix has form P₀+diag(2G·k+|k|²). Its interpolation from points with barycenter k loses only the scalar variance of those points. I check every barycentric mesh point of denominator m=5 on each simplex, with a separate 3-interval subdivision vertically for hcp. Here is a variance proof. Round the barycentric coordinates times m to integers randomly, preserving their sum and each expectation. At each step move two fractional entries in opposite directions to an endpoint in their current unit intervals, with probabilities making the mean change zero. This fixes at least one entry. Every pair product has nonincreasing expectation (a pair moved together loses a variance). Thus final off-diagonal covariances are nonpositive, row sums zero and each diagonal ≤1/4. The physical variance after division by m is the sum over unordered pairs of minus their covariance times squared vertex distance divided by m². With diameter ≤1 it is ≤4/(8m²). The extra independent vertical variance is ≤(π/c)²/36. Total loss <0.024. The code rounds mesh coordinates to 12 decimals, affecting the low diagonal by <1e−10.

|gap test|fcc|hcp|
|---|---:|---:|
|b|28.506300|35.499414|
|sizes P, J|1009, 44|2002, 81|
|middle Cholesky|passed|passed|
|min eigenvalue after addition, m=3,5,7 (each)|0.11702778|0.12036484|
|point counts at m=5|126|84|

Both minima occur at Γ. The table is a finite float test with the above extension to all k. A naive k-grid estimate would be inadequate for energies. Extending a grid trial unchanged to a centered reciprocal parallelepiped about each point would add 2∑|Bᵢ|²/(12mᵢ²) per atom by averaging the kinetic cross term. At the 8 grids this is about 0.0169 and 0.0136 Ry/atom, over a thousand times the splitting. One must conjugate the state by a plane wave at zone wraps. This argument by itself is only one-sided.

### Polynomial trials and an integration rule with no k convergence assumption

I avoid estimating the smoothness of the exact Bloch projector. I specify my own frame by polynomials on the wedge, then bound its error. Use (u,v,w) uniform coordinates on the unit cube before weighting. Map onto tetrahedron OABC by
\[
 k=u[(1-v)A+v((1-w)B+wC)],\quad J=6u^2v.
\]
For the triangle prism replace the bracket by (1−v)A+vB and add wπ/c vertically, J=2u. These are the normalized Jacobians by differentiation. All components of k are multi-affine.

I chose a fixed finite real plane-wave subspace per material. The columns are a QR basis of approximate occupied eigenvectors at selected k points, keeping |G|≤39 **without shifting**. To select points cheaply I first used radius 9 with a coarser FFT on the m=7 mesh, adding the point with greatest remaining squared row norm after weighting the coefficients by 1+|G|² and projecting out previous rows. I recomputed the sampled orbitals at radius 39 and used 66 vectors in fcc, 128 in hcp. The quality of this selection and of these iterative solves affects tightness only.

On the tensor Chebyshev extrema grid in 2(u,v,w)−1, I took the first n eigenvectors of the reduced matrix and rotated each frame to a common orientation by the orthogonal polar factor of overlap with the center frame. The interpolant U is a matrix of n columns in the finite subspace, of degrees m=(16,12,10). The code often stores the transpose. Treat the numerical coefficients as defining the trial, including any interpolation noise. With * denoting adjoint put

\[
 S=U^*U,\quad F=S-I,\quad M=U^* H U,\qquad Y=US^{-1/2}.
\]

S and M have componentwise degrees ≤2m and ≤2m+2. For each patch compute their Chebyshev coefficients by a degree 2m+2 transform. The sum of Frobenius norms of F's coefficients bounds its operator norm everywhere since each scalar basis product is ≤1 in absolute value. For M, change to cosine angles. If coefficients are Cᵣ, the pure second derivative in direction i is bounded by Lᵢ=∑ rᵢ²‖Cᵣ‖_F. Evaluate at all nodes of a uniform 40-interval grid in each angle from 0 to π. The extreme eigenvalues throughout are bounded by the grid extremes enlarged by
\[
 (\pi/40)^2\sum_i L_i/8.
\]
This follows by scalar linear interpolation with second derivative error ≤Lᵢ step²/8 (apply the two-endpoint remainder formula), successively in each coordinate, using convex weights and testing all unit quadratic forms. It checks between nodes as well.

Let ε bound ‖F‖, q=⟨Tr F²⟩, and define
\[
 R=\left\langle\|HU-UM\|_F^2\right\rangle,\quad
 B_0=2\langle\mathrm{Tr}[(I-F)M]\rangle-\tfrac12\|s\|_h^2 .
\]
Compute these by tensor Gauss-Legendre of orders 3m+4, applying J and patch weights. Indeed HU has degree at most m+2, UM at most 3m+2. Squaring and including J gives degree at most 6m+6. Gauss is exact through 6m+7 by polynomial division by the nodal Legendre polynomial and orthogonality. The remaining integrals have no higher degrees. The code expands the residual square as
\[
 \mathrm{Tr}(U^*H^2U)-\mathrm{Tr}[(I-F)M^2].
\]
The small projected H² matrix includes the part **outside** the trial basis. Expand H−|k|² in the four fixed operators H(0), 2Gᵢ, precomputing symmetrized Gram products. In particular the extra Gram when H(0) leaves the radius-39 sphere is the matrix of v² minus the Gram from multiplication by v restricted back to the sphere. No high orbital tail is dropped in R.

For ε<1 the isometry Y is well-defined and measurable. The checks below give ε≤1e−6, −0.34 I≤M≤−0.082 I. Congruence gives the Ritz condition used above, with Ritz matrix norm ≤0.35. The identity S⁻¹=I−F+F²S⁻¹ gives a band energy error ≤0.70 q including spin. The trial projected residual squared in mean is ≤R/(1−ε), because projection kills UM and ‖S⁻¹ᐟ²‖²≤1/(1−ε). Consequently
\[
 \boxed{ E\ \ge B_0-0.70q-2R/[0.13(1-\varepsilon)]-2n\tau.}
\]

For an upper bound, use the admissible projector YY*. Compute the auxiliary wedge-mean matrix C=⟨U(I−F)U*⟩ by the same exact quadrature. Convert to spin density σ by diagonalizing C, forming twice the weighted sum of squared orbital moduli, then symmetry averaging. This calculation is in one fixed reciprocal basis on the wedges. Pointwise in k the correction YY*−U(I−F)U* is YF²Y*, positive of trace Tr F². The true trial density therefore differs from σ by a nonnegative function of mass 2q. Every Fourier coefficient changes by ≤2q. Its support is inside radius 78 by plane-wave differences and symmetry. With L²=∑_{0<|G|≤78} h_G, take L=2000 as an upper bound (index box half lengths ≤66,66,107, lengths ≥0.73, W≥101). For the h-norm of σ−s, use exact symmetry below radius 40 and upper bound the squared tail by 8π/(1599 W) times the sum of squared unsymmetrized coefficients there, since averaging rotations and phases is contractive. Denote the resulting norm bound by a. Then
\[
 \boxed{E\ \le B_0+0.70q+\tfrac12(a+4000q)^2+2n\tau.}
\]

### Finite Fourier details

For the bounds I used s from the 38,72,40 runs at m=6 and 6×6×4, and V₀ through 40. W is 101.306 or 202.612. Fourier sums use integer indexing with row i bounded in absolute value by radius times |Aᵢ|/(2π). The convolution grid 135×135×135 or 135×135×216 has every length strictly larger than 2(39+40)|Aᵢ|/(2π). This ensures no wrap at needed outputs even in the v² calculation (sum of two orbital and two potential index bounds). It also resolves all differences for the density. In the gap test, P has max indices (7,7,7) or (7,7,11). Differences fit inside the 72×72×72 or 72×72×120 potential arrays and the v² convolution uses 108×108×108 or 108×108×180, exceeding the sum of two potential index bounds plus those differences. Real signed coefficients permit real-input FFTs. The real-space arrays for the potential are real by evenness.

For τ the sums of |V_G| on 40<|G|≤55 are 1.79493e−11 (fcc) and 2.35359e−11 (hcp), rounded up. Beyond 55 divide into shells [j,j+1), j≥55. Each contains ≤(3(j+1)+1)³ points by the index bound. Each coefficient is bounded by
\[
 (2n/W)e^{-0.02j^2}\left[8\pi/j^2+
 (2\pi)^{3/2}0.008(9.113+1.699(3+0.04(j+1)^2))\right].
\]
The summed remainder is <1e−18 by the first term and ratio <0.14. I used τ=3e−11 in both cells.

## 3. Evaluation and numerical checks

All inequalities in k use the whole wedges. The following figures for M already include the interpolation remainder.

|patch|ε bound|M min bound|M max bound|R patch|q patch|
|---|---:|---:|---:|---:|---:|
|OLKW|1.621e−7|−0.331136|−0.082762|5.3442e−11|6.0344e−16|
|OLUW|1.741e−7|−0.331141|−0.082757|5.3144e−11|4.6125e−16|
|OXUW|1.595e−7|−0.331058|−0.082840|5.6360e−11|6.0382e−16|
|hcp|1.127e−7|−0.331343|−0.083184|1.0974e−10|6.1217e−17|

|quantity per cell|fcc|hcp|
|---|---:|---:|
|B₀, Ry|−1.40582178675342|−2.81185843769993|
|R, Ry²|5.405958e−11|1.097415e−10|
|q|5.50e−16|6.12e−17|
|a², low part|7.045e−13|9.408e−14|
|a², tail allowance|1.91e−16|3.93e−16|
|middle block minimum before Cholesky|5.3958|5.0676|

To show convergence of the trial rather than assume it, here are variations. The smaller bases are the initial QR columns. The error test R includes the effect of the orbital cutoff, basis selection, iterative solver, frame interpolation and all their interactions.

|basis count f,h|polynomial degrees|fcc B₀|hcp B₀|fcc R|hcp R|
|---|---|---:|---:|---:|---:|
|66,128|10,8,6 f / 10,8,7 h|−1.405821786714|−2.811858437694|7.46e−11|1.13e−10|
|46,92|12,10,9|−1.405821786689|−2.811858437608|4.41e−10|6.59e−10|
|66,128|12,10,9|−1.405821786752|−2.811858437700|5.48e−11|1.10e−10|
|66,128|16,12,10|−1.405821786753|−2.811858437700|5.41e−11|1.10e−10|

The independent tighter SCF runs finished with h residuals 1.35e−9, 7.29e−9, with E unchanged within 1e−13. The DIIS systems sometimes triggered an ill-conditioning warning. In particular, the hcp tighter run stalled near 2.5e−6 for several steps before converging at step 15. I did not infer accuracy from the mixing weights. A further frozen-potential run at 34,64,37 gave fcc −1.4058217874934 and −1.4058217867407 at m=8,10, and hcp −2.8118584360638 and −2.8118584375794. These changes agree in scale with the finer-grid corrections in Section 1.

### Checks independent of the residual bounds

* For a deliberately nonuniform simple state choose k on the centered reciprocal parallelepiped, transporting into B by reciprocal shifts of the periodic parts. Take p=0 in fcc and p=0 and the third reciprocal basis vector in hcp. For each p take coefficients √0.8 and √0.2 on p and p+G₁, with G₁ the first reciprocal basis vector. The supports are disjoint. The diagonal kinetic mean uses ⟨|k|²⟩=∑|Bᵢ|²/12. The only nonconstant density harmonics are ±G₁ of amplitude 0.8n each. Independently I evaluated real-space covariant gradients with two Gauss points per k coordinate, used a real-space potential, and solved Poisson on the FFT grid from the real-space density. On both 12³ and 20³ this agreed with the analytic computation to 1e−15 Ry.

|cell|kinetic|external|Hartree|sum, Ry|
|---|---:|---:|---:|---:|
|fcc|1.946525338418|−0.367391206212|0.073412009787|1.652546141993|
|hcp|4.081294896806|0.413250516321|0.165177022020|4.659722435147|

* For ABC fcc the integer direct-cell change P has rows (−1,1,0),(0,−1,1),(1,1,1), determinant 3. Rotate to the hexagonal orientation. Sites 0 and ±(1/3,2/3,1/3) in that cell generate exactly the fcc set since the positive shift is a primitive vector. I get I=−3.717455735767947. To avoid conflating grid error with folding, I compared a three-orbital calculation directly with three primitive one-orbital solves at (k+j e₃)P⁻ᵀ, j=−1,0,1, in fractional reciprocal row coordinates. These are the three cosets, since the shift has order three. The reference density has coefficients tripled on the primitive reciprocal lattice and zero elsewhere, so each folded block is the same primitive Hamiltonian in the infinite representation. I used the frozen m=8 fcc density. The comparison tests both external and Hartree factors, diagonalization, and shifting. The frozen energies include subtraction of the half norm.

|ABC grid|K,D,Q|primitive Ry/atom|ABC Ry/atom|max band difference|
|---|---|---:|---:|---:|
|4×4×2|20,48,24|−1.4058000862930|−1.4058000862986|3.38e−12|
|6×6×3|24,48,27|−1.4058215770718|−1.4058215772349|9.49e−11|

An additional standalone three-atom SCF run at 15,36,17 on 4×4×2 gave −4.214947664233 Ry/cell. The primitive 4³ grid at that radius gave −1.404971622485 Ry/cell. The grids do not fold to each other, and these coarse results differ by 10.93 micro-Ry/atom. This is why I used matched k representatives for the actual comparison.

### Rounding, tolerances and comparison with the estimate

No floating quantities were enclosed. In particular this applies to geometry, shell tests, exponentials, Ewald sums, Fourier coefficients, transforms and matrix products, the gap Cholesky and eigenvalue tests, polynomial coefficients, coefficient sums and angular grid eigenvalues, Gauss nodes, weights and all integrals. I used double precision. The SCF and reduced eigenvector iterations need **no** convergence allowance in the proof since their outputs just specify s and the trial. Boundary indices can also be defined by the actual finite lists (use complete symmetry orbits for s). The small positive shell tolerance in the code extends radii by less than 1e−8. The support and padding arguments have room for this.

The following are quantitative allowances, not guaranteed floating-point error bounds. They describe how accurate the finite calculations need to be for the reported intervals.

* Allow 1e−12 Ha/cell on each I. Allow b up to 29 and 36 respectively for high block positivity, and use the computed b in forming the Schur test. Allow 0.1 in the middle minima and 0.02 in the final mesh minima, including propagated error in that test. The interpolation loss still leaves both positive.
* The uniform tests only need ε below 1e−6 and the M interval within [−0.34,−0.082]. Even errors of 5e−7 in ε and 0.0005 Ry in the extremal M tests would suffice. I rounded τ upward by at least 6e−12.
* Allow 1e−11 Ry/cell on B₀, R up to 5.7e−11 and 1.15e−10 Ry² respectively, q up to 1e−13 and a up to 2e−6. These include all preceding errors in the final scalar quantities. In particular there is room for about 2.9e−12 and 5.2e−12 of absolute error in R, which involves cancellation. As a **sampled** check I applied H directly on larger 144×144×144 or 144×144×225 grids at three points of each patch to the reduced Ritz vectors. The absolute differences from the compressed calculation were ≤7.4e−15 for the Rayleigh energies and ≤4.3e−14 for the squared residuals. This checks arithmetic and normalization independently of the v² expansion. It does not replace any all-k test. The measured s symmetry discrepancies were <5e−24, and the density orbit average agreed with a second implementation within 7e−16 per coefficient.

With these allowances I obtain lower endpoints before final outward rounding of about −1.4058217877004 and −2.8118584395992, and upper endpoints −1.4058217866813 and −2.8118584375679. Here is the comparison for the final rounded bounds, using the first table's point estimates.

|material|lower minus estimate, micro-Ry/atom|upper minus estimate, micro-Ry/atom|
|---|---:|---:|
|fcc|−0.001001|+0.000199|
|hcp|−0.001083|+0.000067|

Each is on the expected side, though the empirical uncertainties of the original point estimates are larger than those distances. Combining the rounded electronic endpoints as lower fcc minus upper hcp/2 and upper fcc minus lower hcp/2, and adding 2I(fcc)−I(hcp), gives 9.239935 and 9.242285 micro-Ry/atom before the ion rounding allowance and final outward rounding.

### Errors encountered and scope

My initial index stride for the atom list put an extra site at the origin in hcp and would have given zero stride for ABC. A symmetry assertion on the external potential failed and printing the positions exposed the error. I fixed the stride before computing the quoted hcp or ABC energies. I also tested a weaker rank penalty in the gap calculation that left negative test eigenvalues. The certificate above uses the stronger penalty and larger retained block. This changes only a rank-n comparison operator. It leaves both physical Hamiltonians fixed.

I have not proved a bound on machine roundoff or the true minimizing state's spectral gap. The gap used here is for an explicit supporting linear problem. The verdict is for the model as specified, without a zero-point or exchange-correlation term.

## Appendix. Complete rerun

Save each Python block under its heading in the working directory. Run the shell block there. Files with suffix 0, 1, 2, 3 are successive SCF runs, with 2 used in the estimate and 3 used in the proof. The driver arguments of he.py are cell (f,h,b for primitive fcc, hcp, ABC), K,D,Q, planar and vertical grid counts (0 repeats the planar count), vertical half-shift flag, output stem, starting stem or a dash, and tolerance. The log columns are iteration, frozen expression, expression with density correction, density residual, total Davidson step count, time. Files sel, raw, basis, mat and C store selected points, trial vectors, QR basis, operator matrices and integrated density matrix. Small differences in eigenspaces and pivot choices may occur. Read sector lines as patch weight, uniform norm test, lower and upper M tests, mean trial trace with first-order inverse correction, residual square, overlap error square and time. The total line gives B₀,R,q. The rho line gives total charge and the two squared density terms. All programs run sequentially with one thread.

### he.py

### est.py

### separate.py

### checks.py

### gap.py

### train.py

### checkgap.py

### compress.py

### integ.py

### density.py

### audit.py
