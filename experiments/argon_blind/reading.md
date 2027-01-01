|Quantity|Result|Uncertainty or allowance|Status|
|---|---:|---:|---|
|Minimum energy, Ry per primitive cell|**−6.146605295**|±0.000000002 Ry|estimate, all k|
|Largest fourth level, Ry|**0.51038420**|±0.00000005 Ry|sampled and refined, numerical estimate|
|Smallest fifth level, Ry|**0.77430477**|±0.00000005 Ry|sampled and refined, numerical estimate|
|k for each extremum|**Γ = (0,0,0)** modulo the reciprocal lattice|tested down to 0.001 in units of 2π/a|search, no certified localization|
|Grid-16 infimum, Ry per cell|[−6.146605305, −6.1466052948]|outward rounded, no rounding-error certificate|proved inequalities + floats, sampled k|
|Continuum one-sided results, Ry per cell|[−6.223956, −6.139939]|includes explicit k allowance, no rounding-error certificate|proved inequalities + floats|

The level uncertainties are for the values at the candidate extrema. A search can miss a competing extremum. The energy errors are empirical allowances, without a statistical interpretation. I used no tail extrapolation.

## Conventions and derivation

I read the given atomic potentials as Hartree data and **doubled both** when forming the operator. The zero-mode deletion applies to the two multiplication potentials. I kept the entire nonlocal operator. I found no incompatible definitions. A fixed rank of four at each k is an ansatz that needs checking because the number constraint is a mean.

Write $b=2\pi/a$, use $k$ in physical units in formulas, and use units of $b$ in all coordinate lists and in the code's k arguments. The reciprocal vectors are $G=bz$ with integer components of like parity, by taking dot products with the three primitive vectors. With the cell basis $W^{-1/2}e^{iGx}$ put $q=G+k$. For $d=G-G'\ne0$ the local matrix is
$$
 L_d=\frac2W e^{-s^2|d|^2/2}\left[-4\pi Z/|d|^2+C_1(2\pi)^{3/2}s^3\right].
$$
Indeed the smeared Coulomb term is the potential of a Gaussian of charge $-Z$, as one sees by applying the radial Laplacian. Its Fourier transform follows from Poisson's equation. Periodization unfolds the cell integral into a whole-space Fourier integral, understood for Coulomb via the Poisson equation with the zero mode removed.

For each projector the column in the fiber is its Fourier transform at $q$ divided by $\sqrt W$. This follows by pairing a Bloch plane wave with each translate, cancelling the lattice Bloch phases between bra and ket and unfolding. Set $F_r=(2\sqrt\pi r)^{3/2}e^{-r^2q^2/2}/\sqrt W$. The five rows of the real matrix $P$, in order, are
$$
 F_{r_0},\qquad (2/\sqrt{15})(3-r_0^2q^2)F_{r_0},\qquad
 \sqrt2 r_1 q_j F_{r_1}\quad(j=1,2,3).
$$
The first uses $Y_{00}=1/\sqrt{4\pi}$. Applying $-\Delta_q$ to that transform implements multiplication by $|x|^2$, and the second radial normalization contributes $2/(\sqrt{15}r_0^2)$. For the Cartesian harmonics $\sqrt{3/(4\pi)}x_j/|x|$, use $i\partial_{q_j}$ and the normalization ratio $\sqrt2/r_1$. Their common phase $-i$ cancels. Thus the nonlocal matrix is $P^t D P$ with $D=2\,\mathrm{diag}(h^0,h^1_{11} I_3)$. In particular the two s projectors have overlap $\sqrt{3/5}$ and are used as given, without orthogonalizing them.

With real plane-wave coefficient rows $X$ for occupied states, $r_d=2\langle\sum_{i,G}X_{i,G}X_{i,G-d}\rangle_k$ in the question's integral convention. The real symmetric fiber matrix permits this choice. Define
$$
 h_d=8\pi/(W |d|^2),\quad Q(r)=\tfrac12\sum_d h_d |r_d|^2,\quad
 H_t= q^2+P^t D P+L+h t .
$$
Here $L_0=h_0=0$ and the last two terms are convolution matrices with entries $L_d$ and $h_d t_d$. Varying $Q$ gives $h t$ in the matrix, with the spin factor already in the density. For a trial state of density $r$,
$$
 E(g)= E_0+L\cdot r+Q(r)
     = 2\langle\mathrm{Tr}\,H_t g\rangle_k-Q(t)+Q(r-t).
 \tag{1}
$$
$E_0$ contains kinetic and nonlocal energy. Dots use conjugation as appropriate. In all formulas $r_0=8$ when the subscript denotes a Fourier index.

## Numerical method

Signed permutations preserve the reciprocal lattice and the kinetic and atomic operators (the three p rows rotate together). Transforming $g$ preserves the energy, and averaging over the group can only lower it by convexity. This justifies making the density symmetric. The wedge is $1\ge x\ge y\ge z\ge0$, $x+y+z\le3/2$ from the nearest square and hexagonal zone faces. Grid $n$ consists of $L^*/n$ modulo $L^*$, centered at Γ. I enumerated the closed zone, sharing a boundary point among its tied copies, then combined signed permutations. When a finite basis or projected space breaks a boundary equivalence, one can mix the represented states after the reciprocal translations. Symmetrizing the resulting density is realized by mixing the corresponding rotated states too. This gives a legitimate trial state and preserves the mean linear part.

* I first used $|G+k|^2\le C$ and a block Davidson iteration, starting in the 110 lowest kinetic modes. I preconditioned the residual with $(2+q^2)^{-1}$ and restarted at 9 blocks. I used the four lowest Ritz vectors for SCF. I mixed densities by minimizing the Hartree norm of a linear combination of recent defects with coefficients summing to one, followed by a 0.65 update. Later I used **common spheres** $|G|^2\le C$ for all wedge points. The latter permit sharing basis vectors across k. The 380 Ry sphere has 31,415 waves.
* Real FFTs on an odd cubic grid of side $M$ implement the convolution and density correlation. Like-parity difference vectors congruent mod $M$ differ by a nonzero vector of length at least $\sqrt3 M$ in reciprocal units. For $\sqrt3 M>4\sqrt C/b$ there is no collision of required differences, even for a translated sphere. The FFT lengths are thus exact padding choices. At 380 Ry I used 75. Density averaging uses the multiplicities of the signed permutation orbits.
* To reduce the cost I made a common orthonormal subspace from occupied snapshots at 100 Ry, projected the k-dependent matrices, and enriched at higher cutoff with residuals in the **full** sphere. In detail, stack the four residuals per point times $\sqrt{2w_k}/\sqrt{2+|G|^2}$. Take leading left singular vectors to combine these rows, divide once more by $\sqrt{2+|G|^2}$, project off the existing space and orthonormalize. The stopping diagnostic $J$ is the sum of squares of the stacked matrix before adding rows. After enrichment I compressed with the eigenvectors of the weighted mean occupation matrix. The SCF and integrations in this space still evaluate the actual plane-wave kinetic, Gaussian projector and potential matrices. I checked residuals again away from the training grid.
* The projected SCF at 225 Ry used 135 functions on grid 12. I enriched at 380 using grid 10 and the resulting potential. I integrated on grids through 16 with this potential, then iterated the 380 Ry projected SCF with 160 functions on grid 16. The reported point estimate uses the final 380 Ry result. At the checked points the first four bands are well separated from the fifth. Below I also test the occupation count by a Schur complement for a nearby trial potential.

## Energy convergence

My initial estimate written down was −6.146606 Ry with about $10^{-6}$ uncertainty. Here are early self-consistent energies on the very coarse primitive grid 3, using moving spheres. They illustrate the hard core. The k error is substantial on that grid.

|Cutoff (Ry)|E (Ry)|
|---:|---:|
|25|−5.985898292913|
|45|−6.115831213674|
|80|−6.141253200681|
|125|−6.143392374104|
|180|−6.143499691070|

To isolate the cutoff I held the **final** input potential fixed on grid 10. The quantity tabulated is twice the occupied Ritz sum averaged over k minus the input $Q$. For each sphere I mapped the input density to its available differences. For the first six rows I restricted 120 functions from the 380 Ry space to each sphere and rediagonalized. For 500 I enlarged the full space and enriched it anew. This measures convergence along a sequence of trial spaces, with residual diagnostics. I did not assume each entry was an exact SCF minimum.

|C (Ry)|Fixed-potential sum less Q (Ry)|$J$|
|---:|---:|---:|
|125|−6.146485258451|6.06e−7|
|180|−6.146602085523|8.94e−9|
|225|−6.146605058930|3.92e−10|
|280|−6.146605263259|1.81e−11|
|330|−6.146605271694|8.27e−12|
|380|−6.146605272212|7.91e−12|
|500|−6.146605272268|2.53e−13|

At 500 the starting 160 functions gave −6.146605272221, then 174 gave the listed value. As an independent cutoff test at Γ, using the same early grid-3 potential (from 180) throughout, direct plane-wave solves gave the following spin-included sums less $Q$.

|C|125|180|225|280|350|420|550|
|---|---:|---:|---:|---:|---:|---:|---:|
|Ry|−5.74261991941|−5.74273904631|−5.74274199200|−5.74274219319|−5.74274220178|−5.74274220197|−5.74274220197|

On grid 10 at 380 with the input from 225, increasing the common subspace from 155 to 175, 195 and 215 functions gave $J=1.97\,10^{-7},5.12\,10^{-10},2.43\,10^{-12},2.67\,10^{-13}$. Compression to 160 discarded occupation $3.8\,10^{-16}$. On six grid-16 points (indices 0, 1, 26, 67, 112, 148 in lexicographic order, zero based), continuing with full-plane-wave Davidson at the final potential to $2\,10^{-9}$ preconditioned residual changed the spin-included sum by at most $8.5\,10^{-11}$ Ry. I used the earlier grid-16 orbitals for this comparison, so it includes their response to the small potential update.

The following grid test uses that 160-dimensional space and the fixed 225 input. This avoids folding in an SCF stopping error.

|n|Wedge points|Occupied sum less Q (Ry)|$J$|
|---:|---:|---:|---:|
|4|8|−6.146216439800|2.20e−12|
|6|16|−6.146595286635|9.99e−13|
|8|30|−6.146604890196|1.23e−12|
|10|48|−6.146605272233|2.73e−13|
|12|74|−6.146605293332|7.17e−13|
|14|106|−6.146605294771|8.10e−13|
|16|149|−6.146605294882|8.62e−13|

The grid-16 output density differed from that input by $Q(r-t)=1.16924\,10^{-11}$ Ry. Starting the final SCF with that output gave

|Iteration|$\sqrt{Q(r-t)}$|E (Ry)|Γ fourth Ritz level|
|---:|---:|---:|---:|
|0|1.94e−8|−6.1466052948704|0.51038420208|
|1|5.13e−9|−6.1466052948704|0.51038420390|
|2|8.40e−10|−6.1466052948704|0.51038420388|
|3|2.41e−10|−6.1466052948704|0.51038420413|
|4|5.91e−12|−6.1466052948704|0.51038420406|

My separate energy allowances are as follows. I inferred these allowances from the changes under refinement.

|Source|Ry|Basis for allowance|
|---|---:|---|
|Plane-wave cutoff|4e−10|about seven times the last grid-10 change, also checked at Γ|
|k integration|7e−10|over six times the 14 to 16 change after a much larger 12 to 14 change|
|Self-consistency within the space|5e−11|exceeds the before/after change and the initial grid-16 quadratic mismatch|
|Subspace, eigensolver and floating arithmetic|5e−10|full-space checks and residual trends above, including variation across k|

I rounded the sum up, including rounding the answer. Rapid grid convergence is consistent with a separated occupied cluster. Finite cutoffs and compression can spoil exact periodic smoothness, so I did not extrapolate an exponential.

## Whole-zone edge search

I searched the whole wedge including its boundary with uniform Cartesian steps $1/m$ in units of $b$. Here are the best **nonzero** grid competitors. Γ won on every mesh. These meshes use the conventional integer grid in the closed zone, distinct from the primitive integration grids above.

|m|Wedge points|Best fourth away from Γ|Its k times m|Best fifth away from Γ|Its k times m|
|---:|---:|---:|---|---:|---|
|8|89|0.50982243|(1,1,0)|0.79268715|(1,0,0)|
|16|505|0.51025546|(1,1,0)|0.77910228|(1,0,0)|
|32|3345|0.51035277|(1,1,0)|0.77551809|(1,0,0)|

I used 86 leading occupied basis functions plus full-sphere fifth eigenvectors at Γ, $(.5,.5,.5),(1,0,0),(1,.5,0),(.75,.75,0),(.3,.2,.1)$. I evaluated projected Gaussians by expanding only $\exp(-r^2 q\cdot\delta k)$ through degree 9 about $(.55,.27,.14)b$, retaining the other factors. The maximum entry difference from direct projector evaluation every 120th point of the finest mesh was $3.2\,10^{-13}$. The search approximation can be substantially less accurate than the direct values. At two held-out points $(.625,.375,.25)$ and $(.09,.09,0)$ the fifth was high by $2.18\,10^{-6}$ and $3.27\,10^{-8}$ respectively. The fourth agreed within $4.5\,10^{-9}$ at all eight direct checks. I used full plane waves for the reported edges.

I refined around Γ on 153 directions proportional to $(16,i,j)$, $0\le j\le i\le16$. These are changes relative to the search model at Γ, taking the most competitive direction separately for each band.

|Radius in b units|Maximum change of 4|Minimum change of 5|
|---:|---:|---:|
|0.05|−4.0332e−5|3.0822e−3|
|0.02|−6.3995e−6|4.9799e−4|
|0.01|−1.5992e−6|1.2467e−4|
|0.005|−4.0092e−7|3.1180e−5|
|0.001|−1.7531e−8|1.2473e−6|

The flattest fourth-level direction in this test was [110]. The direct levels 2 through 4 coincide at Γ within numerical accuracy. The nearly quadratic changes and the high symmetry support the location. This search is **not a proof** of the global extrema, or even a proof of the signs of all directional curvatures.

|Full Γ solve, C|Input density|Fourth|Fifth|
|---:|---|---:|---:|
|180|380, grid 16|0.510384553461|0.774304931039|
|225|225, grid 12|0.510384229492|0.774304782787|
|280|380, grid 16|0.510384205048|0.774304770735|
|380|380, grid 16|0.510384204062|0.774304770302|
|500|380, grid 16|0.510384204057|0.774304770299|

Here the density is mapped to the available differences. This includes a change of density in the 225 row. The full solves used a preconditioned residual tolerance of $10^{-9}$.

I also evaluated one more density response on primitive grid 18 (199 representatives) at the final potential. The direct energy was −6.14660529487976 Ry, with $J=8.36\,10^{-13}$ and $Q(r-t)=8.67\,10^{-20}$. Solving Γ with that output density and a tighter $10^{-10}$ tolerance gave 0.510384203920 and 0.774304770311 Ry. These changes are well below the quoted level allowances, which also cover the 225 to 380 changes, projection checks at Γ and rounding. I have not converted residuals to a certified error on the self-consistent potential.

For a direct check of the finest refinement I restarted the five-vector full 380 Ry solve from the Γ orbitals, with tolerance $10^{-10}$. The changes from Γ in Ry were

|Radius|Direction|Fourth|Fifth|
|---:|---|---:|---:|
|.01|[100]|−1.52449e−5|1.24683e−4|
|.01|[110]|−1.59739e−6|1.24676e−4|
|.01|[111]|−6.14587e−6|1.24674e−4|
|.001|[100]|−1.52466e−7|1.24733e−6|
|.001|[110]|−1.59673e−8|1.24733e−6|
|.001|[111]|−6.14669e−8|1.24733e−6|

The small difference from the 153-direction table at .001 along [110] illustrates the limits of using the reduced search space for very small splittings.

## Independent checks

**(a) Atomic transforms.** I used adaptive radial quadrature to radius 6 bohr with absolute tolerance $10^{-14}$ and relative tolerance $10^{-13}$. For the Coulomb transform I subtracted the point charge analytically and integrated the localized erfc correction with $j_0$. For projectors along the z axis I used $\sqrt{4\pi(2l+1)/W}\int r^2R_i^l j_l(qr)dr$ after removing the phase. The other p components follow by rotation. All three real-space radial norms passed within $2\,10^{-13}$. The omitted Gaussian tails at 6 are negligible at this precision.

|q|Smeared Coulomb, Ry|Gaussian, Ry|s1|s2|p parallel|
|---:|---:|---:|---:|---:|---:|
|0|deleted|deleted|.07502531|.11622872|0|
|1.083944|−.61567814|−.05149625|.07071443|.10522850|.04385270|
|1.251631|−.44751528|−.04990780|.06933323|.10176070|.04942551|
|3|−.04297879|−.02753626|.04768124|.05154532|.07482203|
|6|−.00123913|−.00317562|.01223958|−.00395853|.02819579|
|10|−2.66583e−6|−1.89776e−5|.00048738|−.00178017|.00089910|
|14|−6.28341e−10|−8.76717e−9|3.87282e−6|−3.34850e−5|3.33123e−6|

Before rounding, maximum absolute differences were $1.12\,10^{-16}$ Ry or less for each local part and $2.78\,10^{-17}$ or less for each projector.

**(b) Symmetry.** A separate dense diagonalization and explicit pair-difference summation used $C=12$, moving spheres, grid 4 and 0.45 mixing. The 8-point wedge gave −5.4936391660138675 Ry. Without symmetry reduction or density symmetrization, the 89 closed-zone representatives of 64 points including shared boundaries gave −5.493639166013872 Ry. Both had $\sqrt{Q(r-t)}=9.26\,10^{-10}$ and sampled edges 0.50442945435 and 0.82733578729.

**(c) Simple state over all k.** Use the centered reciprocal primitive parallelepiped spanned by the rows $t_i$ of $b(\mathbf{1}_{3\times3}-2I)$ where the first matrix is all ones. Occupy $(|0\rangle+|-t_1\rangle)/\sqrt2$ and $|t_i\rangle$ for all three i, translating the wave labels as needed to return to B. Besides charge 8 there are coefficients 1 at $\pm t_1$. Route one used the FFT of the four orbitals for density, and the trace with a five-wave matrix. Route two used the scalar projector overlaps for each orbital, kinetic $2(4\cdot3b^2/4+3.5\cdot3b^2)$ and potential terms $2L_{t_1}+8\pi/(3Wb^2)$. Tensor Gauss–Legendre orders 4, 6, 8, 10 gave 11.109483922825, 11.109483921091, 11.109483921091, 11.109483921091 Ry respectively. At order 10 the two values were 11.109483921090895 and 11.109483921090880 Ry.

**(d) Double counting.** At 380, grid 16, before the final SCF I explicitly applied the kinetic diagonal and formed the projector overlaps of the occupied states. The resulting $E_0=21.044156675332335$, $L\cdot r=-34.91585273038938$, $Q(r)=7.725090760186641$ give −6.146605294870405 Ry. The spin-included band sum was 1.578485490847158. Subtracting $Q(t)$ gave −6.146605294882094. Adding the mismatch from (1) leaves a discrepancy of $-3.1\,10^{-15}$ Ry in direct minus reconstructed energy. At final SCF the mismatch is negligible and the two routes in the projected calculation agreed within $3\,10^{-15}$ Ry.

**Implementation errors encountered.** The first FFT gather had an unnecessary transpose. A separate subspace-growth routine initially omitted the transpose of the projector array in a batched product. Both raised shape errors before producing results. I corrected both, reran, and checked the matrix conventions by the independent sums above.

## One-sided results

### From a state to two variational inequalities

The following is a paper argument. The admissible set is convex and the nonlinear part is the nonnegative quadratic form $Q$ composed with a linear map. For any admissible trial $g$ of finite energy and any trial charge $t$ for which the forms exist, (1) and nonnegativity give
$$
 8\mu+2\left\langle\sum_j\min(0,\lambda_j(H_t(k))-\mu)\right\rangle_k-Q(t)
 \ \le\ E\ \le\ E(g).
 \tag{2}
$$
In the spectral basis, each diagonal occupation lies in $[0,1]$, giving the sum of negative parts after subtracting the chemical potential. Its contribution back uses only the **mean** trace. In particular one can take $t=r(g)$. With one common separating $\mu$, the left side is just the lowest four sum with spin less $Q(t)$. If the trial fills these eigenstates of $H_t$, the upper minus lower is exactly $Q(r-t)$. Otherwise one also owes a linear minimization error. Merely inserting Ritz eigenvalues on the left can invalidate the lower bound. The argument works for a weighted grid too, with its own infimum. A discrete upper bound does not by itself bound the continuum problem.

Here is how I evaluated (2) beyond a finite-matrix comparison. The inequalities, padding and tail arguments are on paper. The finite sums, diagonalizations, eigenvalue counts, orthogonality and residuals below are **ordinary double precision**, with no interval enclosure of their rounding errors.

### Auxiliary operator and counting

Use the final grid-16 charge for $t$ through $|d|^2\le400$, zero above, and also truncate $L$ there to form an auxiliary operator $A$. The missing local multiplication operator has norm below $10^{-10}$ Ry. Indeed the reciprocal spacing exceeds 1, so shell $j\le|d|<j+1$ has at most $(2j+3)^3$ points by packing half-unit balls. Sum this times $.060\exp(-.08 j^2)$ from 20, using the explicit local formula (successive terms have ratio below .05). I therefore subtract $8\,10^{-10}$ on the lower side. Choosing a truncated $t$ in (2) is free.

I use a uniform bound on the five projector columns. For clarity put $U(k)=P^*$, and let $G_0$ be the on-atom overlap, identity except $(G_0)_{12}=(G_0)_{21}=\sqrt{.6}$. Then $U^*U\preceq G_0+10^{-7} I$. More generally for a unit physical direction $e$ and $0\le j\le4$, differentiating the Bloch sum gives the periodized atomic columns times $(-i e\cdot x)^j$ in unfolded coordinates. Their Gram matrix is the on-site moment plus lattice cross terms. To see the latter are tiny, each absolute weighted column is bounded by $100\exp[-|x|^2/(4\cdot .352^2)]$ by maximizing the polynomial times the remaining Gaussian. Thus each translated overlap at $R$ is bounded by
$$
 10^4(2\pi\cdot .352^2)^{3/2}\exp[-|R|^2/(8\cdot .352^2)] .
$$
Use the same shell packing in units of the direct spacing $a/\sqrt2$ from shell 1. Even after multiplying by five the sum is below $10^{-10}$. Phases of the p columns do not change the norm estimates.

For a count at $u=.60$, split low and high at $|G+k|^2=40$, writing $V$ for the truncated local plus Hartree matrix. The coefficient absolute sum is 34.59027714. The high block of $A-u$, excluding the nonlocal part, is at least $cI$ with $c=40-u-\sum|V_d|>0$. Let $B=V_{hl}$, and split the columns of $P$ into $P_l,P_h$. Minimizing over the high components after replacing that block by $cI$, or completing the square with the shift $Bx/c$ for low vector $x$, gives the following lower test matrix on the low space.
$$
 T_l-u+V_{ll}-B^*B/c+
 (P_l-P_h B/c)^*\!
 \left[D^{-1}+(G_0+10^{-7}I-P_lP_l^*)/c\right]^{-1}
 (P_l-P_h B/c).
$$
Here $D$ is positive definite. The exact eliminated expression for the replacement uses $P_h P_h^*$ in place of its Gram upper bound. Matrix inversion reverses that order. Hence a positive fifth eigenvalue of the test matrix excludes a fifth level below $u$ in the **infinite** fiber, by the positive high block and the min-max principle.

I computed $B^*B=(V^2)_{ll}-V_{ll}^2$ and $P_hB$ by convolution. Only high momenta through $20+\sqrt{40}$ are needed in the latter. FFT side 63 has shortest alias $63\sqrt3 b$ greater than $2(20+\sqrt{40})$, enough for both products at the required indices. On all 149 representatives the smallest fifth test eigenvalue was **+0.16141108** at Γ. For comparison, raising the split to 45 and 50 at Γ gave +0.17130029 and +0.17345221. The four trial Rayleigh values at each point were below .511, so precisely four levels lie below .60 there. This count uses symmetry of the infinite operator.

### Residual bound for the sum of eigenvalues

Let $X$ now denote the four orthonormal trial **columns** at a node, $F=X^*AX$, $R=AX-XF$. When $F<u$ and the count above holds,
$$
 0\le \mathrm{Tr}\,F-\sum_{i=1}^4\lambda_i(A)
 \le \mathrm{Tr}[(u-F)^{-1}R^*R].
 \tag{3}
$$
For proof write $C=u-F$ and $M=(u-A)_+$. Then $C\preceq X^* M X$, and $M^{1/2}X$ maps onto the rank-four positive space since $C>0$. Thus
$$
 \mathrm{Tr}\,C^{-1} X^*(u-A)^2 X\ \ge\
 \mathrm{Tr}\,(X^* M X)^{-1}X^*M^2 X=\mathrm{Tr}\, M.
$$
Expand the left as $\mathrm{Tr}\,C+\mathrm{Tr}\,C^{-1}R^*R$ and use the variational principle for the other direction.

I took the 380 Ry trial orbitals used for the double-counting check. Maximum Gram defect in Frobenius norm was $1.29\,10^{-14}$ or less. The spin-summed weighted Rayleigh trace of $A$ was 1.578485478629181, giving **−6.146605294870907** after $Q(t)$ subtraction. The largest compressed level was .510384204063 or less. The weighted spin sum of $\|R\|_F^2$ was $1.76866\,10^{-8}$, including modes outside the sphere. The residual calculation used FFT side 81, storing the entire local product out to $|G|\le\sqrt{380}+20$, with nonlocal output through $|G+k|=40$. Both supports fit within half the shortest alias length. The remaining projector norm is below $10^{-25}$ by summing the squared Gaussian formulas in the same packing shells from 40 (each entry bounded by $(1+|q|^2)e^{-.05|q|^2}$). Using (3) directly gives −6.146605492232 before local tail allowance.

One can do better with the same residual. Denote the parts inside and outside the common 380 sphere by $R_i,R_o$. A separate in-sphere evaluation gave spin-weighted mean square $3.61322\,10^{-11}$ or less for $R_i$. Set $Z=T_o^{-1}R_o$ outside, zero inside, where $T=q^2$ is at least 352 there. Use
$Y=(X-Z)(I+Z^*Z)^{-1/2}$ in (3). The norm of $A-T$ is below 56 by the local sum and projector norm below. Also $\|F\|<.55$ (the smallest compressed value was −.541358 to six decimals). With $r=\|R\|_F$ the trace of the new compression can drop by at most $1.2r^2/352$. Indeed before normalization the change is $-Z^*T Z+Z^*(A-T)Z$, with trace norm bounded by $(1+56/352)r^2/352$. The normalization of the $F$ term costs at most $.55\|Z\|_F^2$ in trace. The same bound on the upward change of the top eigenvalue follows from the Rayleigh quotient. Even taking the smallest weight as $1/4096$ gives a new maximum below .511.

The residual of $Y$ has Frobenius norm bounded by
$\|R_i\|_F+57 r/352$. To see this, project $A(X-Z)-(X-Z)F$ onto the orthogonal complement of the columns of $Y$ and use the contracting normalization. Consequently by the triangle inequality in weighted mean square, (3) costs at most
$$
 1.2\,s/352+
 (\sqrt{3.614\,10^{-11}}+57\sqrt{s}/352)^2/.089
 <8.60\,10^{-9},\qquad s=1.770\,10^{-8}.
$$
Thus with the local allowance, the **grid-16 infimum** in untruncated plane waves lies between −6.146605305 and −6.1466052948 Ry in this floating evaluation. The upper end is from the actual trial energy. These endpoints are rounded outward, conditional on the numerical work. They do not include an error estimate for integrating over k.

### Going from the grid to all k with explicit losses

Here I give weaker one-sided numbers with a paper allowance for k, to distinguish the empirical grid test from an inequality. Write $A=T+V+J J^*$, $J=U D^{1/2}$ (any equivalent factor of $D$ works). Uniform bounds $a_j$ for the norm of the j-th directional derivative of $J$ can be taken as
$$
 (4.578,1.360,.756,.498,.372)\quad (j=0,\ldots,4).
$$
For verification, align the direction with a p axis. The on-site s block of the Gram of the differentiated $U$ for indices $i,l=0,1$ is
$$
 \frac{r_0^{2j}\Gamma(3/2+i+l+j)}
 {(2j+1)\sqrt{\Gamma(3/2+2i)\Gamma(3/2+2l)}} .
$$
The largest p entry is $3r_1^{2j}\Gamma(5/2+j)/[(2j+3)\Gamma(5/2)]$ from the parallel component. Odd cross terms vanish. Sandwich by the factor of $D$, take the square root of the largest eigenvalue and allow the lattice tail above. Thus $\|A''\|/2\le 1+a_1^2+a_0 a_2<6.32$ and $\|A^{(4)}\|/24\le(a_0a_4+4a_1a_3+3a_2^2)/12<.52$ by the product rule. The kinetic term has an unbounded first derivative, but its quadratic Taylor identity is exact on the common form domain.

**Lower.** Tile reciprocal space into tetrahedra of the scaled bcc grid, putting $h=b/16$. Each ordinary cube of side $2h$ has a body center. On every common square face join both adjacent centers to each face edge, giving four tetrahedra in the two facing pyramids. This fills space with edge squares $4,4,3,3,3,3$ times $h^2$. At $k$ with vertex barycentric weights $p_v$, Taylor expansion about k gives
$$
 A(k)\succeq\sum_v p_v A(v)-d(k)I,\qquad d(k)=6.32\sum_v p_v|v-k|^2.
$$
The weighted variance equals $\sum_{v<w} p_v p_w |v-w|^2$, at most $1.5h^2$ by $\sum p_v^2\ge1/4$. Its mean is $h^2$ since $\mathbb E p_v p_w=1/20$ for distinct vertices. Use (2) with $\mu=.55$ for the auxiliary operator. Minimizing the trace of a weighted sum is bounded below by the weighted sum of minima, now at $\mu+d(k)<.60$ at each vertex. Exactly four values enter each minimum. Therefore the loss is just $8\langle d\rangle$. The vertex weights integrate equally by translation symmetry of the bcc tetrahedra (one can also average the tessellation over grid translations). Across zone boundaries one uses reciprocal reindexing. Applying the sampled lower result with the local allowance just once gives **$E\ge-6.223956$ Ry** after outward rounding.

**Upper.** Use the grid-16 trial states as constants in the translated Voronoi cells of the k grid, with reciprocal relabeling. Include the same symmetry and boundary mixtures as in the density calculation. This is a continuum state, with unchanged density. Its offset $u$ is inversion and cubic symmetric with $\mathbb E|u|^2=(19/32)h^2$ and $|u|^2\le5h^2/4$. For example integrate in the positive octant $[0,1]^3$ cut by $x+y+z\le1.5$, subtracting the three corner simplices from the unrestricted simplex. The kinetic correction is $8\mathbb E|u|^2$. For $N=JJ^*$ I found
$$
 \beta=2\sum_v w_v\,\mathrm{Tr}\, X_v^*(\Delta_k N(v)/2)X_v=-2.0084858216
$$
by differentiating the projector formulas. The mean energy through second order is the sampled upper energy plus $(8+\beta/3)\mathbb E|u|^2$, or −6.13994658877 Ry. Odd orders vanish. The remainder is at most $8(.52)(5/4)h^2\mathbb E|u|^2=7.23\,10^{-6}$ Ry rounded up. Hence **$E\le-6.139939$ Ry** in the same sense. This particular continuum trial is deliberately simple. The wider interval reflects the bounds on interpolation and the piecewise constant state.

## Scope

I did not certify floating arithmetic, prove an error bar of $10^{-8}$ in the continuum, or exclude unsampled band extrema. The narrow estimate uses convergence experiments. The wider interval uses inequalities to account for the omitted basis and unsampled k, with finite computations in floats. No literature energy, ionic constant, exchange or correlation has been used.

## Appendix. Reproduction

I used the supplied system Python and packages in /work, with one numerical process at a time and thread counts set to one. Each Python invocation below is a separate run. The largest SCF transform cache is about 0.55 GB, with another array of about the same size for the matrix product. The runs write relative-path NPZ checkpoints for densities, orbitals, subspaces, spectra and search meshes. The small driver below consolidates my commands. I removed interactive expression entry points from the modules.

To extract into a fresh subdirectory of /work and rerun, from /work use

```sh
mkdir rerun
cd rerun
awk '/^### File / {f=$3; next} /^\x60\x60\x60/ && f!="" {if (p) {close(f); f=""; p=0} else p=1; next} p {print >f}' ../reading.md
sh reproduce.sh > calculations.log
```

For the direct SCF the numeric columns are iteration, elapsed seconds, sum of iteration counts, orbital tolerance, square root of the Hartree mismatch, direct E, occupied sum less input Q, discrepancy after the correction, and maximum fourth value. The projected SCF drops the two orbital iteration columns and gives the fourth Γ value. In the grid series the columns are n, point count, sum less Q, preconditioned mean square J, unpreconditioned mean square, maximum fourth and elapsed seconds. The final two scripts print intermediate numbers for the one-sided calculations. The simpler uncorrected residual bound is printed in bound.py and the sharper correction cost in refine.py.

### File reproduce.sh

```sh
#!/bin/sh
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=/work/pkgs
python3 -u -c "from core import scf; scf(25,3,'s25')"
python3 -u test.py
python3 -u tails.py
python3 -u -c "from pod import sample; sample(100,6,'s180','x100')"
python3 -u -c "from pod import trial; trial()"
python3 -u -c "from grow import grow; grow(225,'r100','x100','x225',10,13,24,1e-12)"
python3 -u -c "from grow import dosc; dosc(225,'r100','x225','r225',12,d=135)"
python3 -u -c "from grow import grow; grow(380,'r225','x225','x380',10,7,20,2e-12,75,162)"
python3 -u -c "from evals import series; series(380,'r225','x380',(4,6,8,10,12,14,16),162,out='f380')"
python3 -u -c "from grow import dosc; dosc(380,'f380','x380','r380',16,tol=5e-11,d=160)"
python3 -u -c "from confirm import cutoff; cutoff()"
python3 -u -c "from confirm import verify; verify()"
python3 -u checks.py
python3 -u simple.py
python3 -u -c "from levels import reference; reference()"
python3 -u -c "from levels import search; search()"
python3 -u closeup.py
python3 -u -c "from count import check; check()"
python3 -u -c "from count import count; count(16,40)"
python3 -u bound.py
python3 -u refine.py
```

### File core.py

```python
import numpy as np, time,itertools,sys
from scipy.fft import rfftn,irfftn
from scipy.linalg import eigh
a=10.04; b=2*np.pi/a; W=a**3/4
def square(X):return np.einsum('ij,ij->i',X,X)
def bcc(R):
    m=int(np.ceil(R/2))
    z=np.mgrid[-m:m+1,-m:m+1,-m:m+1].reshape(3,-1).T*2
    z=np.vstack((z,z+1))
    return z[square(z)<=R**2+1e-9]
def grid(n,full=False,typ='p'):
    if typ=='p': z=bcc(n*1.2)
    else:
        z=np.mgrid[-n:n+1,-n:n+1,-n:n+1].reshape(3,-1).T
    h=np.abs(z); t=h.sum(axis=1)
    sel=(t*2<=3*n)&(h.max(axis=1)<=n)
    z=z[sel]; h=h[sel]; t=t[sel]
    w=1/(1+(t*2==3*n)*np.where(h.min(axis=1)==0,2,1)+(h.max(axis=1)==n))
    if not full:
        z,idx=np.unique(np.sort(h)[:,::-1],axis=0,return_inverse=True)
        w=np.bincount(idx,weights=w)
    assert abs(w.sum()-n**3*(1 if typ=='p' else 4))<1.e-8
    return z/n, w/w.sum()
def loc(q2):
    return np.where(q2>0,2/W*np.exp(-.08*q2)*(-32*np.pi/np.maximum(1.e-10,q2)-7.1*(2*np.pi)**1.5*.4**3),0)
def proj(q,q2):
    def s(r):return (2*np.sqrt(np.pi)*r)**1.5/np.sqrt(W)*np.exp(-.5*r*r*q2)
    r=.31738081; t=.35161921; p=s(r)
    return np.vstack((p,p*(3-r*r*q2)*(2/np.sqrt(15)),q.T*(s(t)*np.sqrt(2)*t)))
h=2*np.array([[10.24948699,-2.16984522],[-2.16984522,5.60251627]])
D=np.diag([0.,0.]+[2*4.97880101]*3); D[:2,:2]=h
class Model:
    def __init__(self,cut,M=None):
        self.cut=cut; R=np.sqrt(cut)/b
        self.pool=bcc(R+1.2)
        if M is None:M=next(i for i in [9,15,21,25,27,33,35,39,45,49,55,63,75,81,99] if i>4*R/np.sqrt(3))
        self.M=M
        z=bcc(2*R)
        self.z=z
        t=np.sort(np.abs(z),axis=1)
        key=(t@np.array([1,100,10000]))
        self.keys,idx,self.ix,self.mult=np.unique(key,return_index=True,return_inverse=True,return_counts=True)
        self.q2=square(z[idx])*b*b
        self.L=loc(self.q2); self.H=8*np.pi/W/np.maximum(self.q2,1.e-10); self.H[0]=0.
        self.gi=self.index(z)
        self.rho=np.zeros(len(idx)); self.rho[0]=8
        self.update(self.rho)
    def index(self,z):return (z%self.M)@np.array([self.M**2,self.M,1])
    def update(self,rho):
        self.rho=rho; self.V=self.L+self.H*rho
        c=np.zeros(self.M**3)
        np.add.at(c,self.gi,self.V[self.ix])
        self.fx=rfftn(c.reshape((self.M,)*3)).real.copy()
    def map(self,keys,rho):
        ix=np.searchsorted(keys,self.keys).clip(0,len(keys)-1)
        return np.where(keys[ix]==self.keys,rho[ix],0)
    def start(self,path):
        with np.load(path+'.npz') as d:self.update(self.map(d['keys'],d['rho']))
    def sym(self,den):
        c=irfftn(den,s=(self.M,)*3).ravel()
        return np.bincount(self.ix,c[self.gi],minlength=len(self.keys))/self.mult
class Op:
    def __init__(self,m,k):
        self.m=m; q=(m.pool+k)*b; s=square(q); idx=np.where((square(m.pool)*b*b if getattr(m,"fixed",False) else s)<=m.cut+1.e-10)[0]
        self.z=m.pool[idx]; self.gi=m.index(self.z)
        self.T=s[idx]; self.P=proj(q[idx],self.T)
        self.DP=D@self.P
    def fft(self,X):
        M=self.m.M
        c=np.zeros((len(X),M**3)); c[:,self.gi]=X
        return rfftn(c.reshape((-1,M,M,M)),axes=(1,2,3))
    def apply(self,X):
        M=self.m.M; c=self.fft(X); c*=self.m.fx
        y=irfftn(c,s=(M,)*3,axes=(1,2,3),overwrite_x=True).reshape((len(X),-1))[:,self.gi].copy()
        return y+self.T*X+(X@self.P.T)@self.DP
    def dense(self,n):
        idx=np.argsort(self.T)[:n]; g=self.z[idx]
        M=self.m.M; v=irfftn(self.m.fx,s=(M,)*3).ravel()
        A=v[self.m.index(g[:,None,:]-g[None,:,:])]+self.P[:,idx].T@self.DP[:,idx]
        A.flat[::len(A)+1]+=self.T[idx]
        return A,idx
    def solve(self,X=None,nb=4,tol=1.e-8,show=False):
        if X is None:
            A,idx=self.dense(110)
            X=np.zeros((nb,len(self.T)))
            X[:,idx]=eigh(A,subset_by_index=[0,nb-1])[1].T
        Y=self.apply(X)
        for it in range(100):
            e,U=eigh(Y@X.T,subset_by_index=[0,nb-1],check_finite=False)
            x=U.T@X; y=U.T@Y
            r=y-e[:,None]*x
            r/=(self.T+2)
            err=np.sqrt(square(r))
            if show:print(it,e,err)
            if err.max()<tol:return e,x,it+1
            if len(X)>=nb*9:X=x;Y=y
            p=r[err>tol*.2]
            p-= (p@X.T)@X
            p-= (p@X.T)@X
            d,v=eigh(p@p.T)
            good=d>d[-1]*1.e-13
            p=(v[:,good]/np.sqrt(d[good])).T@p
            Y=np.vstack((Y,self.apply(p))); X=np.vstack((X,p))
        raise ValueError((e,err))
def scf(cut,n,path='test',start=None,tol=1.e-9,full=False,typ='p',M=None):
    t0=time.time()
    m=Model(cut,M)
    if start:m.start(start)
    K,w=grid(n,full,typ); Xs=[None]*len(K)
    print('params',cut,n,len(K),m.M,len(m.keys),flush=True)
    hist=[]; etol=1.e-4
    for j in range(45):
        den=np.zeros_like(m.fx); E0=S=nit=0; es=[]
        for i,(k,wi) in enumerate(zip(K,w)):
            op=Op(m,k)
            e,x,it=op.solve(Xs[i],tol=etol); Xs[i]=x
            den+=2*wi*np.sum(abs(op.fft(x))**2,axis=0)
            E0+=2*wi*(square(x.T)@op.T+((x@op.P.T)*(x@op.DP.T)).sum())
            S+=2*wi*sum(e); nit+=it
            es.append(e)
        r=m.sym(den)
        f=r-m.rho
        H=.5*((m.H*m.mult*r)@r)
        V=(m.L*m.mult)@r
        E=E0+V+H; B=S-.5*((m.H*m.mult*m.rho)@m.rho)
        err=np.sqrt(.5*((m.H*m.mult*f)@f))
        print('%2d %10.3f %4g %8.1g %8.1g %17.13f %17.13f %9.2g %8.5f'%(j,time.time()-t0,nit,etol,err,E,B,E-err**2-B,max(row[3] for row in es)))
        np.savez(path,rho=r,keys=m.keys,E=E,B=B,V=V,H=H,E0=E0,S=S,es=es,K=K,w=w,old=m.rho,err=err)
        if err<tol and etol<=tol*.1:break
        hist.append((m.rho,f));hist=hist[-9:]
        F=np.array([x[1] for x in hist]); A=(F*(m.H*m.mult))@F.T
        c=np.linalg.solve(A+np.eye(len(A))*A[-1,-1]*1.e-12,np.ones(len(A)))
        m.update((c/c.sum())@(np.array([x[0] for x in hist])+.65*F))
        etol=max(tol*.1,min(etol,err*.02))
    print(E0,V,H,S)
```

### File test.py

```python
from core import *
for cut,prev in zip([45,80,125,180],[25,45,80,125]):
    scf(cut,3,'s%d'%cut,'s%d'%prev,2.e-6)
```

### File tails.py

```python
from pod import *
def tails(cuts):
    t=time.time()
    for c in cuts:
        m=model(c,'s180');op=Op(m,0)
        e,x,it=op.solve(tol=2.e-8)
        np.savez('g%d'%c,X=x,z=op.z)
        print(c,len(op.z),m.M,it,e[0],e[3],2*sum(e)-.5*((m.H*m.mult*m.rho)@m.rho),time.time()-t)
tails([125,180,225,280,350,420,550])
```

### File pod.py

```python
from core import *
def model(cut,path,M=None):
    m=Model(cut,M);m.fixed=True
    m.start(path)
    return m
def sample(cut,n,start,out,tol=2.e-8):
    m=model(cut,start); Xs=[]; t0=time.time()
    for k in grid(n)[0]:
        op=Op(m,k)
        e,x,it=op.solve(tol=tol); Xs.extend(x)
        print(round(time.time()-t0,2),k,e,it)
    np.savez(out,X=Xs,z=op.z)
def lift(op,src):
    with np.load(src+'.npz') as d:
        old=d['z']; X=d['X']
    i=op.m.index(op.z); j=op.m.index(old)
    o=np.argsort(i); idx=o[np.searchsorted(i[o],j).clip(0,len(i)-1)]
    good=(op.z[idx]==old).all(axis=1)
    C=np.zeros((len(X),len(i))); C[:,idx[good]]=X[:,good]
    return C
def orth(X):
    return np.linalg.qr(X.T,mode='reduced')[0].T.copy()
def projectors(q,K):
    return np.array([proj(t,square(t)) for k in K for t in [q+k*b]])
def solve(A,T,P,K,nb=4):
    es=[]; xs=[]
    for k,p in zip(K,P):
        h=A+p.T@D@p
        for c,t in zip(k,T):h+=c*t
        e,x=eigh(h,subset_by_index=[0,nb-1],check_finite=False,overwrite_a=True)
        es.append(e+b*b*k.dot(k));xs.append(x.T)
    return np.array(es),np.array(xs)
def column(V,X):
    return [((X*v)@X.T) for v in V]
def batches(n,d=10):
    for i in range(0,n,d):yield slice(i,min(n,i+d))
class Pod:
    def __init__(self,m,X):
        self.m=m; self.op=op=Op(m,np.zeros(3)); self.X=X
        self.T0=(X*op.T)@X.T
        self.T=column(2*b*b*op.z.T,X)
        self.F=None
    def cache(self):
        M=self.m.M; s=(M,M,M//2+1)
        self.F=np.empty((len(self.X),)+s,dtype=complex)
        for sl in batches(len(self.X)):self.F[sl]=self.op.fft(self.X[sl])
        self.F=self.F.view(float).reshape(len(self.X),-1)
    def prepare(self,n,typ='p'):
        self.K,self.w=grid(n,typ=typ); self.P=self.getP(self.K)
    def getP(self,K):
        q=b*self.op.z
        P=[]
        for sl in batches(len(K),32):
            pp=projectors(q,K[sl]).reshape(-1,len(q))
            P.append(pp@self.X.T)
        return np.vstack(P).reshape(len(K),5,-1)
    def local(self):
        if self.F is not None:
            f=self.m.fx.copy()*(2/self.m.M**3);f[:,:,0]*=.5
            f=np.repeat(f.ravel(),2)
            return (self.F*f)@self.F.T
        C=np.empty_like(self.X)
        for sl in batches(len(self.X)):
            x=self.X[sl];C[sl]=self.op.apply(x)-x*self.op.T-(x@self.op.P.T)@self.op.DP
        return C@self.X.T
    def density(self,R):
        den=np.zeros_like(self.m.fx)
        if self.F is not None:
            tmp=R@self.F
            den=np.einsum('ij,ij->j',self.F,tmp).reshape(-1,2).sum(axis=1).reshape(den.shape)
        else:
            d,U=eigh(R);Z=U[:,d>1.e-15].T@self.X
            for sl in batches(len(Z)):
                den+=np.einsum('i,ijkl->jkl',d[d>1.e-15][sl],abs(self.op.fft(Z[sl]))**2)
        return self.m.sym(den)
    def run(self,A,nb=4):
        e,x=solve(A,self.T,self.P,self.K,nb)
        S=2*self.w@e[:,:4].sum(axis=1)
        u=x[:,:4].reshape(-1,len(A))
        R=(u.T*np.repeat(2*self.w,4))@u
        return S,e,R,x
    def sc(self,n,out,tol=1.e-7,itmax=18,save=True):
        m=self.m; t0=time.time()
        self.prepare(n); hist=[]
        for j in range(itmax):
            Vp=self.local(); A=self.T0+Vp
            S,e,R,x=self.run(A)
            r=self.density(R)
            f=r-m.rho
            H=.5*((m.H*m.mult*r)@r);V=(m.L*m.mult)@r
            E0=S-(Vp*R).sum()
            E=E0+V+H; B=S-.5*((m.H*m.mult*m.rho)@m.rho)
            err=np.sqrt(.5*((m.H*m.mult*f)@f))
            print('%2d %7.2f %10.3g %17.13f %17.13f %9.2g %.11f'%(j,time.time()-t0,err,E,B,E-err**2-B,e[0,3]))
            if save:np.savez(out,rho=r,keys=m.keys,E=E,B=B,V=V,H=H,E0=E0,S=S,es=e,K=self.K,w=self.w,old=m.rho,err=err)
            if err<tol:break
            hist.append((m.rho,f));hist=hist[-8:]
            F=np.array([x[1] for x in hist]); G=(F*(m.H*m.mult))@F.T
            c=np.linalg.solve(G+np.eye(len(G))*G[-1,-1]*1.e-13,np.ones(len(G)))
            m.update((c/c.sum())@(np.array([x[0] for x in hist])+.65*F))
        return B,A,R,x
def trial():
    m=model(100,'s180')
    p=Pod(m,orth(lift(Op(m,0),'x100')));p.cache()
    B,A,R,x=p.sc(12,'r100',1.e-9)
    print('R',np.sqrt(np.maximum(eigh(R)[0],0)))
    for n in [3,4,5,6,7,8,10,12,14,16,18,20,24,28]:
        t=time.time()
        p.prepare(n)
        S,e,R,x=p.run(A)
        print(n,len(p.K),S-.5*((m.H*m.mult*m.rho)@m.rho),e[:,3].max(),time.time()-t)
```

### File grow.py

```python
from pod import *
def norm(m,r):return (.5*((m.H*m.mult*r)@r))
def grow(cut,start,src,out,n=10,steps=12,block=24,goal=1e-11,M=None,keep=155):
    t=time.time()
    m=model(cut,start,M);op=Op(m,0)
    K,w=grid(n); u=np.repeat(np.sqrt(2*w),4)
    X=orth(lift(op,src))
    q=b*op.z
    P=projectors(q,K).reshape(-1,len(q))
    Y=np.empty((0,len(q))); denom=np.sqrt(op.T+2)
    print('grow',cut,n,m.M,len(K),len(op.T))
    for i in range(steps+1):
        H=[]
        for s in batches(len(X)-len(Y),6):
            v=X[len(Y):][s];H.append(op.apply(v)-(v@op.P.T)@op.DP)
        Y=np.vstack([Y]+H);del H
        A=Y@X.T
        T=column(2*b*q.T,X)
        p=(P@X.T).reshape(-1,5,len(X))
        e,x=solve(A,T,p,K)
        S=2*w@e.sum(axis=1)-norm(m,m.rho)
        C=x.reshape(-1,len(X))*u[:,None]
        R=C@Y
        U=C@X
        R-=(e-b*b*square(K)[:,None]).reshape(-1,1)*U
        for j in range(3):
            R+=2*b*((C*np.repeat(K[:,j],4)[:,None])@X)*q[:,j]
        L=(x@p.transpose(0,2,1))@D
        for s in batches(len(K),6):
            R.reshape(len(K),4,-1)[s]+= (L[s]@P.reshape(len(K),5,-1)[s])*u.reshape(-1,4,1)[s]
        R/=denom
        d,V=eigh(R@R.T)
        err=d.sum()
        print(i,len(X),'%.12f %.4g %.4g %.2f'%(S,err,d[-1],time.time()-t))
        if err<goal or i==steps:
            dd,Q=eigh(C.T@C)
            good=dd>1.e-16; good[:-keep]=False
            print('kept',good.sum(), 'discard',dd[~good].sum())
            np.savez(out,X=Q[:,good].T[::-1]@X,z=op.z)
            break
        B=V[:,-block:].T@R/denom
        for _ in range(2):B-= (B@X.T)@X
        X=np.vstack((X,orth(B)))
        del U,R
def dosc(cut,start,src,out,n=12,M=None,tol=2e-8,d=120):
    m=model(cut,start,M);op=Op(m,0)
    X=orth(lift(op,src)[:d])
    p=Pod(m,X)
    print('sc',cut,n,len(X),m.M)
    if len(X)*m.M**3<75000000:p.cache()
    p.sc(n,out,tol)
```

### File evals.py

```python
from grow import *
def series(cut,start,src,ns=(8,10,12,14,16),d=160,M=None,out=None):
    t=time.time();m=model(cut,start,M);op=Op(m,0)
    X=orth(lift(op,src)[:d])
    p=Pod(m,X)
    Y=np.empty_like(X)
    for sl in batches(len(X),6):
        u=X[sl];Y[sl]=op.apply(u)-(u@op.P.T)@op.DP
    A=Y@X.T
    print('series',cut,start,src,len(X),m.M,'init',time.time()-t)
    for n in ns:
        K,w=grid(n)
        S=E0=err=var=0; R=np.zeros_like(A);es=[]; xs=[]
        for s in batches(len(K),16):
            Q=projectors(b*op.z,K[s])
            P=(Q.reshape(-1,len(op.T))@X.T).reshape(-1,5,len(X))
            e,x=solve(A,p.T,P,K[s])
            es.extend(e);xs.extend(x)
            S+=2*w[s]@e.sum(axis=1)
            C=x.reshape(-1,len(X))*np.repeat(np.sqrt(2*w[s]),4)[:,None]
            R+=C.T@C
            U=C@X
            rs=C@Y
            for j in range(3):
                rs+=2*b*b*((C*np.repeat(K[s,j],4)[:,None])@X)*op.z[:,j]
            rs-=(e-b*b*square(K[s])[:,None]).reshape(-1,1)*U
            rs=rs.reshape(len(Q),4,-1)
            U=U.reshape(len(Q),4,-1)
            L=U@Q.transpose(0,2,1)
            rs+=(L@D)@Q
            err+=np.einsum('ijk,k,ijk->',rs,1/(op.T+2),rs)
            var+=np.sum(rs**2)
            E0+=np.sum((U**2).sum(axis=1)*np.array([square((op.z+k)*b) for k in K[s]]))+((L@D)*L).sum()
        B=S-norm(m,m.rho)
        print(n,len(K), '%.14f %.3g %.3g %.12f %.2f'%(B,err,var,max(e[3] for e in es),time.time()-t))
    r=p.density(R)
    H=norm(m,r);V=(m.L*m.mult)@r
    E=E0+H+V; delta=norm(m,r-m.rho)
    print('E0 V H S E B delta diff',E0,V,H,S,E,B,delta,E-B-delta)
    if out:np.savez(out,rho=r,keys=m.keys,E=E,B=B,V=V,H=H,E0=E0,S=S,es=es,K=K,w=w,old=m.rho,err=delta**.5,xs=xs)
```

### File confirm.py

```python
from evals import *
def cutoff():
    for cut in [125,180,225,280,330,380]:
        series(cut,'r380','x380',(10,),120)
    grow(500,'r380','x380','x500',10,3,14,3.e-13,90+1,164)
def verify(cut=380):
    m=model(cut,'r380');K,w=grid(16)
    op=Op(m,0); X=orth(lift(op,'x380'))
    d=np.load('f380.npz'); print('verify')
    for i in [0,1,26,67,112,148]:
        k=K[i]
        op=Op(m,k)
        U=d['xs'][i]@X
        e0=eigh(op.apply(U)@U.T,eigvals_only=True)
        e,x,it=op.solve(U,tol=2.e-9)
        print(i,k,it,e,max(e0-e),2*sum(e0-e))
```

### File checks.py

```python
from core import *
from scipy.integrate import quad
from scipy.special import erf,gamma,spherical_jn
def fourier():
    for q in [0.,b*np.sqrt(3),2*b,3.,6.,10.,14.]:
        def I(f):
            return quad(f,0,6,epsabs=1.e-14,epsrel=1.e-13,limit=200)[0]
        if q:
            c=-4*np.pi*8/q**2+4*np.pi*I(lambda r:8*r*(1-erf(r/(.4*np.sqrt(2))))*spherical_jn(0,r*q))
            g=4*np.pi*I(lambda r:-7.1*r*r*np.exp(-r*r/.32)*spherical_jn(0,r*q))
            v=2/W*np.array([c,g])
            ref=2/W*np.exp(-.08*q*q)*np.array([-32*np.pi/q**2,-7.1*(2*np.pi)**1.5*.4**3])
            print('loc',q,v, v-ref, sum(v)-loc(q*q))
        vals=[]
        for l,i,r0 in [(0,1,.31738081),(0,2,.31738081),(1,1,.35161921)]:
            u=l+(4*i-1)/2
            def R(r):return np.sqrt(2)*r**(l+2*(i-1))*np.exp(-.5*(r/r0)**2)/r0**u/np.sqrt(gamma(u))
            vals.append(np.sqrt(4*np.pi*(2*l+1)/W)*I(lambda r:r*r*R(r)*spherical_jn(l,q*r)))
            assert abs(I(lambda r:r*r*R(r)**2)-1)<2.e-13
        print('proj',q,np.array(vals),vals-proj(np.array([[0,0,q]]),np.array([q*q]))[[0,1,4],0])
def symmetry(full):
    cut=12; n=4;m=Model(cut);K,w=grid(n,full)
    ops=[Op(m,k) for k in K]
    R=m.z
    mult=np.ones(len(R)) if full else m.mult
    r=np.where(square(R)==0,8.,0.) if full else m.rho
    L=m.L[m.ix] if full else m.L; H=m.H[m.ix] if full else m.H
    arr=[]; M=m.M
    for op in ops:
        u=op.z;g=m.index(u[:,None,:]-u[None,:,:])
        arr.append((g,np.diag(op.T)+op.P.T@op.DP))
    for j in range(45):
        v=np.zeros(M**3);v[m.gi]=L+H*r if full else (L+H*r)[m.ix]
        s=0; d=np.zeros_like(v);emax=-np.inf;emin=np.inf
        for wi,(g,A) in zip(w,arr):
            e,x=eigh(A+v[g],subset_by_index=[0,4])
            s+=2*wi*e[:4].sum()
            emax=max(emax,e[3]);emin=min(emin,e[4])
            d+=np.bincount(g.ravel(),(2*wi*(x[:,:4]@x[:,:4].T)).ravel(),minlength=len(v))
        y=d[m.gi] if full else np.bincount(m.ix,d[m.gi])/mult
        f=y-r
        err=np.sqrt(.5*((H*mult*f)@f))
        if err<1e-9:break
        r=r+.45*f
    print('sym',full,len(K),j,err,s-.5*((H*mult*r)@r)+err**2,emax,emin)
if __name__=='__main__':fourier();symmetry(False);symmetry(True)
```

### File simple.py

```python
from core import *
def simple(n):
    A=np.ones((3,3))-2*np.eye(3); z=np.vstack([np.zeros(3),-A[0],A])
    X=np.eye(5)[1:]; X[0,:2]=2**(-.5)
    E1=E2=0
    u,w=np.polynomial.legendre.leggauss(n)
    U=np.array(list(itertools.product(u*.5,repeat=3)))
    K=U@A; weights=np.prod(np.array(list(itertools.product(w*.5,repeat=3))),axis=1)
    m=Model(6);M=m.M
    c=np.zeros((4,M**3));c[:,m.index(z.astype(int))]=X
    F=rfftn(c.reshape(4,M,M,M),axes=(1,2,3))
    r=irfftn(2*(abs(F)**2).sum(axis=0),s=(M,M,M)).ravel()[m.gi]
    v=m.L[m.ix]@r+.5*m.H[m.ix]@(r*r)
    for k,wi in zip(K,weights):
        q=(z+k)*b; P=proj(q,square(q))
        E1+=2*wi*np.trace(X@(np.diag(square(q))+P.T@D@P)@X.T)
        for p in [(P[:,0]+P[:,1])/np.sqrt(2),*P.T[2:]]:
            E2+=2*wi*(p[:2]@h@p[:2]+D[2,2]*np.dot(p[2:],p[2:]))
    s=3*b*b
    print(n,E1+v,E2+2*(4*.75*b*b+3.5*s)+2*loc(s)+8*np.pi/W/s, v,E2)
for n in [4,6,8,10]:simple(n)
```

### File levels.py

```python
from grow import *
def reference():
    t=time.time()
    pts=np.array([[0.,0.,0.],[.5,.5,.5],[1,0,0],[1,.5,0],[.75,.75,0],[.3,.2,.1],[.625,.375,.25],[.09,.09,0]])
    for cut,start in [(180,'r380'),(225,'r225'),(280,'r380'),(380,'r380'),(500,'r380')]:
        m=model(cut,start,91 if cut==500 else None)
        sol=[];ev=[]
        for k in (pts if cut==380 else pts[:1]):
            op=Op(m,k)
            e,x,it=op.solve(nb=5,tol=1e-9)
            print(cut,k,it,' '.join('%.12f'%z for z in e),round(time.time()-t,1))
            sol.append(x);ev.append(e)
        if cut==380:np.savez('extra',X=np.vstack(sol),z=op.z,ev=ev,K=pts)
def poly(p,order=9):
    from math import factorial
    center=np.array([.55,.27,.14])
    q=(p.op.z+center)*b; q2=square(q)
    h=np.array([v for v in itertools.product(range(order+1),repeat=3) if sum(v)<=order])
    def mp(Z):
        return np.prod([Z[:,j:j+1]**t for j,t in enumerate(h.T)],axis=0)
    coeff=np.array([1/(factorial(i)*factorial(j)*factorial(k)) for i,j,k in h])
    J=mp(q)*coeff
    def mat(r,masks):
        z=(2*np.sqrt(np.pi)*r)**1.5/np.sqrt(W)*np.exp(-.5*r*r*q2)
        return np.hstack([(J.T*z)@(p.X*u).T for u in masks])
    r=.31738081;t=.35161921
    A=mat(r,[1,q2,*q.T]);B=mat(t,[1,*q.T])
    def get(K):
        w=b*(K-center)
        def val(R,C):
            u=mp(-R*R*w)@C
            return (u*np.exp(-.5*R**2*square(w))[:,None]).reshape(len(w),-1,len(p.X))
        g=val(r,A);f=val(t,B)
        s=g[:,0]; v=(3-r*r*square(w))[:,None]*s-r*r*(g[:,1]+2*np.einsum('ijk,ij->ik',g[:,2:],w))
        l=np.sqrt(2)*t*(f[:,1:]+w[:,:,None]*f[:,:1])
        return np.concatenate([s[:,None],(2/np.sqrt(15))*v[:,None],l],axis=1)
    return get
def search():
    t=time.time()
    m=model(380,'r380');op=Op(m,0);d=np.load('extra.npz')
    X=orth(np.vstack([lift(op,'x380')[:86],d['X'][4:30:5]]))
    p=Pod(m,X);A=p.local()+p.T0
    get=poly(p)
    def levels(K):
        return solve(A,p.T,get(K),K,5)[0][:,3:]
    print('setup',time.time()-t)
    print('direct discrepancy',levels(d['K'])-d['ev'][:,3:])
    for n in [8,16,32]:
        K,w=grid(n,typ='c')
        e=levels(K)
        j=np.array([e[:,0].argmax(),e[:,1].argmin()])
        l=np.array([1+e[1:,0].argmax(),1+e[1:,1].argmin()])
        print('mesh',n,len(K),K[j],e[j],K[l],e[l],time.time()-t)
        np.savez('mesh%d'%n,K=K,e=e)
    print('proj diff',np.max(abs(get(K[::120])-p.getP(K[::120]))))
    u=np.array([[1,i/16,j/16] for i in range(17) for j in range(i+1)])
    u/=np.sqrt(square(u))[:,None]
    for r in [.05,.02,.01,.005,.001]:
        y=levels(u*r)-e[0]
        print(r,y[:,0].max(),u[y[:,0].argmax()],y[:,1].min(),u[y[:,1].argmin()])
```

### File closeup.py

```python
from grow import *
m=model(380,'r380')
d=np.load('extra.npz')
ref=d['ev'][0,3:5]
for dr in [.01,.001]:
    for u in np.array([[1.,0.,0.],[1.,1.,0.],[1.,1.,1.]]):
        k=dr*u/np.linalg.norm(u)
        e,x,it=Op(m,k).solve(d['X'][:5],nb=5,tol=1.e-10)
        print(dr,u,it,e[3:]-ref)
```

### File count.py

```python
from evals import *
from scipy.special import gamma
G=np.eye(5); G[0,1]=G[1,0]=np.sqrt(.6)
def moments():
    d=np.linalg.cholesky(D)
    c=[]
    for j in range(5):
        t=.35161921**(2*j)*gamma(2.5+j)/gamma(2.5)*3/(2*j+3)
        H=np.eye(5)*t
        for i,l in itertools.product(range(2),repeat=2):
            H[i,l]=.31738081**(2*j)*gamma(1.5+i+l+j)/np.sqrt(gamma(1.5+2*i)*gamma(1.5+2*l))/(2*j+1)
        c.append(np.sqrt(np.linalg.eigvalsh(d.T@H@d)[-1]))
    print('moments',c,1+c[1]**2+c[0]*c[2],(c[4]*c[0]+4*c[3]*c[1]+3*c[2]**2)/12)
class Count:
    def __init__(self):
        self.m=m=model(380,'r380')
        self.M=M=63
        self.ind=lambda z:(z%M)@np.array([M**2,M,1])
        keep=m.q2[m.ix]<=400.
        v=np.zeros(M**3)
        v[self.ind(m.z[keep])]=m.V[m.ix[keep]]
        self.v=v;self.L=abs(v).sum()
        self.fx=rfftn(v.reshape((M,)*3)).real
        self.vv=irfftn(self.fx**2,s=(M,)*3).ravel()
        self.all=bcc(29/b+1.2)
        print('l1',self.L,'hartree tail omitted',norm(m,np.where(m.q2>400,m.rho,0)))
    def test(self,k,cut,mu=.60):
        M=self.M;c=cut-mu-self.L
        assert c>0 and cut<64
        q=(self.all+k)*b;t=square(q)
        mask=t<cut; z=self.all[mask];N=len(z)
        g=self.ind(z)
        idx=np.zeros((N,N),int)
        for a0 in z.T:idx=M*idx+((a0[:,None]-a0)%M)
        V=self.v[idx]
        L=proj(q[mask],t[mask])
        H=G+1.e-7*np.eye(5)-L@L.T
        W=np.zeros((5,M**3))
        i=(t>=cut)&(t<=(20+np.sqrt(cut)+1e-7)**2)
        W[:,self.ind(self.all[i])]=proj(q[i],t[i])
        Z=rfftn(W.reshape((5,M,M,M)),axes=(1,2,3))*self.fx
        B=irfftn(Z,s=(M,)*3,axes=(1,2,3)).reshape(5,-1)[:,g]
        A=V+(V@V.T-self.vv[idx])/c
        C=L-B/c
        A+=C.T@np.linalg.solve(np.linalg.inv(D)+H/c,C)
        A.flat[::N+1]+=t[mask]-mu
        return N,eigh(A,subset_by_index=[4,4],eigvals_only=True,overwrite_a=True)[0]
def check():
    moments()
    obj=Count()
    for c in [30,35,40,45,50,55]:
        if c>obj.L+1:
            t=time.time()
            print(c,[obj.test(np.array(k),c) for k in [[0.,0,0],[.5,.5,.5],[1.,.25,0]]],time.time()-t)
def count(n,cut,mu=.60):
    t=time.time()
    obj=Count();v=[]
    for i,k in enumerate(grid(n)[0]):
        N,x=obj.test(k,cut,mu)
        v.append(x)
        if i%10==0:print(i,N,min(v),time.time()-t)
    print('final',len(v),min(v),np.argmin(v),max(v),time.time()-t)
```

### File bound.py

```python
from count import *
def curvature(q,T,X,P):
    s=.31738081; t=.35161921
    r2=np.array([s,s,t,t,t])[:,None]**2
    l=(r2**2*T-3*r2)*P
    l[1]+=s*s*(2/np.sqrt(15))*(4*s*s*T-6)*P[0]
    l[2:]-=2*t*t*P[2:]
    c=np.sum(((X@P.T)@D)*(X@l.T))
    for j in range(3):
        dp=-r2*P*q[:,j]
        dp[1]-=(4*s*s/np.sqrt(15))*q[:,j]*P[0]
        dp[2+j]+=np.sqrt(2)*t*(2*np.sqrt(np.pi)*t)**1.5/np.sqrt(W)*np.exp(-.5*t*t*T)
        u=X@dp.T;c+=((u@D)*u).sum()
    return c
def bound():
    t=time.time(); m=model(380,'r380')
    op=Op(m,0); X=orth(lift(op,'x380'))
    data=np.load('f380.npz'); K,w=data['K'],data['w']
    M=81
    ind=lambda z:(z%M)@np.array([M**2,M,1])
    v=np.zeros(M**3)
    v[ind(m.z)]=np.where(m.q2[m.ix]<=400,m.V[m.ix],0)
    F=rfftn(v.reshape((M,)*3)).real
    allz=bcc(40/b+1.2)
    ii=ind(op.z);beta=0;theta=-1;R=0;S=0;gamma=0
    for i,k in enumerate(K):
        U=data['xs'][i]@X
        q=(op.z+k)*b;T=square(q);P=proj(q,T)
        beta+=2*w[i]*curvature(q,T,U,P)
        # full residual in integer FFT storage
        Z=np.zeros((4,M**3));Z[:,ii]=U
        y=rfftn(Z.reshape((4,M,M,M)),axes=(1,2,3))
        y*=F
        Y=irfftn(y,s=(M,)*3,axes=(1,2,3),overwrite_x=True).reshape(4,M**3)
        Y[:,ii]+=T*U
        q1=(allz+k)*b;t1=square(q1); j=(t1<=1600)
        Y[:,ind(allz[j])]+=((U@P.T)@D)@proj(q1[j],t1[j])
        A=Y[:,ii]@U.T
        S+=2*w[i]*np.trace(A)
        theta=max(theta,np.linalg.eigvalsh(A)[-1])
        Y[:,ii]-=A@U
        R+=2*w[i]*np.sum(Y**2)
        gamma=max(gamma,np.linalg.norm(U@U.T-np.eye(4)))
        if i%30==0:print(i,time.time()-t,theta,R)
    B=S-norm(m,np.where(m.q2<=400,m.rho,0))
    j2=2*(1.5**5/20-3*(.5**5/20+.5**4/12+.5**3/6))
    mu=b*b/16**2
    lo=B-R/(.6-theta)
    up=data['E']+j2*mu*(8+beta/3)
    print('theta S B R gram',theta,S,B,R,gamma)
    print('sampled lo up',lo,data['E'])
    print('beta j2 mu up2 err4',beta,j2,mu,up,8*.52*1.25*j2*mu**2)
    print('continuum',lo-8*6.32*mu-8.e-10,up+8*.52*1.25*j2*mu**2)
if __name__=='__main__':bound()
```

### File refine.py

```python
from evals import *
def inside():
    m=model(380,'r380')
    m.V[m.q2>400]=0
    v=np.zeros(m.M**3);v[m.gi]=m.V[m.ix]
    m.fx=rfftn(v.reshape((m.M,)*3)).real.copy()
    op=Op(m,0); X=orth(lift(op,'x380'))
    data=np.load('f380.npz'); K,w=data['K'],data['w']
    Y=np.empty_like(X)
    for sl in batches(len(X),6):
        u=X[sl];Y[sl]=op.apply(u)-(u@op.P.T)@op.DP
    R=S=0; amin=1
    for i,k in enumerate(K):
        x=data['xs'][i]
        U=x@X
        q=(op.z+k)*b;T=square(q);P=proj(q,T)
        y=x@Y+U*(T-op.T)+((U@P.T)@D)@P
        A=y@U.T
        S+=2*w[i]*np.trace(A)
        amin=min(amin,np.linalg.eigvalsh(A)[0])
        R+=2*w[i]*np.sum((y-A@U)**2)
    print('inside',R,S,amin)
    rr=1.770e-8
    cost=1.2*rr/352+(np.sqrt(R)+57*np.sqrt(rr)/352)**2/.089
    print('cost',cost)
def response():
    series(380,'r380','x380',(18,),160,out='d18')
    m=model(380,'d18');op=Op(m,0)
    e,x,it=op.solve(nb=5,tol=1.e-10)
    print('Gamma',it,e[3],e[4])
if __name__=='__main__':inside();response()
```

