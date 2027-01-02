| Statement | Verdict | Reason |
|---|---|---|
| Periodic rHF, identity (1), Lemma S and finite-torus interpretation | HOLDS | Folding and translation averaging work with the primitive nonlocal operator and convex Hartree energy. |
| (C)'s strict common-μ condition as a necessity | FALSE | Filling can be optimal with ties. The no-gap bounds do not use this necessity. |
| Covariance, forms, negative traces, spin and Ry factors | HOLDS | Site phases cancel in h, the form domain is common, and the spin factor multiplies the one-body trace. |
| Lemma 1 and cited Lemma 6′ | HOLDS | Subtract the quadratic upper curvature on the relevant subspace. Here that subspace must be the whole space. |
| C₂ = 1.9124496 for Ar | HOLDS | The cited argument has the required quantifiers. An independent rational check is below. |
| C₂ = 1.7665430 proved for diamond | NOT DECIDED | None of the supplied sources establishes this number. |
| Theorem 1, lower end | HOLDS | The unfolded hat average is an admissible grid ensemble with exactly the same density. |
| Replacing S_max by ⟨S⟩ in general | FALSE | Occupation can concentrate at mesh holes, even for a smooth separable potential. |
| Theorem 1, upper end | HOLDS | A covariant constant extension and centred second differences suffice. |
| All six mesh constants and translation symmetry | HOLDS | Consistent path triangulations and exact Voronoi moments give the printed fractions. |
| Exponential insulator assertion from curvature alone | HOLDS AFTER REPAIR | Use a gapped self-consistent projector and analytic fibres for an exponential error estimate. |
| Theorem 2, both inequalities | HOLDS | The strictly shifted count suffices, and the two hat integrals are uniform. |
| Theorem 2 eventually improves the lower end for every σ,ν | FALSE | High thresholds and macroscopic ties defeat the count comparison. |
| Grid dual plus just the density square for an arbitrary trial | HOLDS AFTER REPAIR | Either fill at the threshold or add the nonnegative linear excess. |
| Lemma 3 | HOLDS | The form square uses Hilbert-space residual columns and a positive complement. |
| Lemma 4 | HOLDS | Maximisation over the window coordinates and min-max give precisely the norm subtraction. |
| Lemma 5, supported Y and cited Lemma 7 | HOLDS | The vertex proof certifies a form lower bound on the required complement. |
| Lemma 5, unsupported Y | HOLDS AFTER REPAIR | Supply a valid T on J and check both extra conditions of Lemma 4. |
| “The rest is finite” and attribution to Proposition 1 | HOLDS AFTER REPAIR | The output is finite dimensional. Infinite tails and cross terms still require bounds. |
| Theorem 3 | HOLDS | Integrate Lemma 3. A useful finite upper trial also requires measurability, capacity and integrability. |
| Automatic fine-grid formula after Theorem 3 | HOLDS AFTER REPAIR | Separate frame values across interfaces and integrate with the correct weights. |
| Proposition 6 for the smooth projector models | HOLDS | A finite local cover gives bounded ranks and graph-norm Taylor estimates without a Fermi gap. |
| §5 ramp calculation for v > 0 | HOLDS | The fraction t is forced by the cell's number, not by the unconstrained energy optimum. |
| §5 universal quadratic obstruction and cubic repair | HOLDS AFTER REPAIR | Interior transverse cuts give a worst case. Alignment, tube volume and what is integrated matter. |
| Direct gap alone permits m = n away from the surface | FALSE | Whole occupied pockets can have more than n levels below ν. |
| B1, arbitrary density functional on the same periodic ensembles | HOLDS | Both transfers preserve the entire density and its weak derivatives. |
| B1, larger periods or arbitrary kinetic-density, exchange or projected Hubbard terms | FALSE | Translation averaging or preservation of the new variable can fail. |
| B2, concavity alone guarantees finite free energies | FALSE | Finite kinetic energy can coexist with infinite entropy. |
| B2, transfer with finite free infima, T ≥ 0, including Fermi–Dirac | HOLDS | Scalar Jensen twice and Tonelli give the entropy inequality. |
| §6 Si and Na mesh and curvature scales | HOLDS | My independent samples agree at the printed precision. Uniform upper bounds are given below. |
| Headline 9.7/L² and 1.06/L² as Theorem 1 guarantees | FALSE | These use Theorem 2 with n̄ set to N. Theorem 1 gives about 11.18/L² and 1.40/L². |
| §6 lower endpoints for the infinite or moving finite continuum basis | FALSE | Truncation can miss negative trace and count, and the hat transfer leaves the cutoff. |
| §6 upper endpoints for the infinite basis | HOLDS AFTER REPAIR | Embed a real feasible grid trial and use its full energy, exact moment and certified curvature. |
| §6 upper endpoints for the moving finite continuum basis | FALSE | The constant extension can use excluded waves. |
| Programs as finite numerical diagnostics | HOLDS AFTER REPAIR | Near ties, sampled moments, fallback, mixed frames and quadrature need explicit labels or corrections. |
| Exact reproduction of §6 and §7 timings, density and individual losses | NOT DECIDED | Shared routines, saved inputs and results are absent. The supplied code is not a certificate. |

## Corrections and counterexamples

Line numbers refer to `no-gap-route.md` unless a source is named. I distinguish an invalid inference from a numerical claim whose proof is absent. The mathematical repairs below leave both formulas in Theorem 1 unchanged. The independent curvature proof gives outward width bounds of **11.18080/L² Ry for Si and 1.39795/L² Ry for Na** for the difference of the two infinite-basis infima. The numerical consequences of using the wrong basis or counts are separate.

### Scope of the preliminary facts

* L5, “No gap is assumed anywhere.” No **Fermi** gap is needed. L134 uses a local spectral separation after a freely chosen number of levels. It proves existence of such a separation, with no quantitative size promised. L9, “with m chosen at a wide step between levels somewhere *above* ν”, is a numerical preference. Compact resolvent need not give a prescribed step width.
* L37, “Lemma 6' of [gap-route-general.md](notes/gap-route-general.md) uses the same number.” The full-space number suffices there. The converse is false. The cited hypothesis can omit up to n dimensions on a cell. A positive curvature supported on the omitted line would go unseen. The present note's own quantifiers are correct. “Proved: argon 1.9124496, diamond 1.7665430.” The argon source does cover all vectors. The supplied general note calls diamond “floats” and contains no proof of this diamond value. Mark it unverified here. Neither number enters Si or Na.
* (C), “there must be one number μ, the same for all k, with exactly N levels of H_k below it.” Too strong as necessity. Two flat coincident lowest levels and N = 1 suffice to see the logical problem. One needs a common filling threshold a.e., with ties allowed, e.g. λ_N ≤ μ ≤ λ_{N+1} for fixed integer rank. No such strict-count necessity is used in the no-gap argument.
* L76, “S(k)Tr γ_k is bounded with the mean trace N” means **in integral**. A trace can be unbounded, e.g. on disjoint sets of measures proportional to 2⁻ʲ fill j low free modes. L74, “The jumps make the density matrix decay slowly in space”, is qualitative. Actual jumps in a consistent gauge can obstruct rapid decay. There need be no jump.
* L77, “For insulators the true rate is exponential” needs regularity and a meaning of insulator. For a self-consistent minimising filled projector with a uniform indirect gap and analytic fibres of the Gaussian model, an exponential **upper estimate on the error** follows. Use its density in (1), bound below on the grid at a common μ and above by sampling that same projector. The occupied trace and density have exponentially small quadrature errors. Indeed a contour resolvent gives an analytic continuation to a uniform strip by compactness, into the common graph domain. Local analytic finite-rank factorisations give the density there by products of H² functions (continue the dual factor analytically), with gauges cancelling. Periodicity and contour shifts give exponential Fourier decay, and the grid selects multiples of L. The density term is squared. A one-sided C₂ and a gap alone give no such rate. Even in a two-band model take a filled band with dispersion εΣ_{j≥1} j⁻⁴ cos(2πjx) and a high flat band. Its grid error is proportional to L⁻⁴. No exponential estimate is needed here.
* L78, “Bounding E_L from below still needs convexity, as in rHF.” Only the particular supporting-plane argument needs a global minorant at the chosen density. Even a bounded nonconvex correction can be bounded below by its infimum.

### Grid lower bounds and filling

L92, “and, for a grid state, the upper bound with ½D(ρ_γ−σ,ρ_γ−σ).” Use **the actual linear trace** for an arbitrary grid state. Adding only the density term to the grand-canonical lower expression works for a Fermi filling of H at that ν with the correct total. In general also add
\[
 2\langle \operatorname{Tr}(H-ν)γ+\operatorname{Tr}(H-ν)_-\rangle_L\ge0 .
\]
For one occupied level of energy 1 and ν = 0 the missing term is 2. Fractional filling means 0 ≤ occupations ≤ 1, with multiplicities, and an exact sum. The number below the threshold must not exceed the target, and including ties must reach it. An arbitrary ν will not do.

L92, “Theorem 2 is better when n̄⟨S⟩ < N·S_max, which holds at larger L.” The comparison is exact at the **same** σ,ν. The eventual assertion fails for high ν, even for free waves, and may fail at a correct filling with an extensive tie. For a flat lowest band half filled, ν at that band, n̄ ≥ 1, N = 1/2, both listed meshes fail the strict test. A flat patch can also be made in the plane-wave setting by cancelling the dispersion on a small ball with a smooth compact momentum projector (take the energy negative there and strictly higher outside), and taking N sufficiently small. A sufficient repair for fixed σ is ν_L → ν*, with strict count of mean N at ν* and zero-measure ties. Uniform local finiteness of the relevant bands and continuity sandwich the shifted counts by continuous smoothed counts, so n̄ → N. L162, “ν is chosen on each grid to make the lower end largest”, needs the distinction between the grid expression and the count-penalised expression discussed below.

### Windows, residuals and integration

* L108, “ν enters through c₀ alone, and c₀ is about λ_{m+1} − ν.” This applies to the explicit **error allowance** for a good span, not to the traces or to arbitrary Y. In diag(0,10) with ν = 0 and m = 1 choose the orthogonal complement nearly parallel to the first vector. The best c₀ is arbitrarily small. Exact low eigenspaces give equality c₀ = λ_{m+1} − ν. The point about no division by an internal distance to ν is correct.
* L114, “If Y is not supported in J, Lemma 7 still gives λ_{m+1} ≥ α, and Lemma 4 applies with β = α.” The first part holds with **some certified T on J of at most m columns**, possibly proportional to the restriction. T = τY as written then has the wrong space. The second part needs M < α and the resulting c₀ > 0. In diag(0,2,4), ν = 0, α = 1, J the first coordinate, T = 2 there, the shifted first block plus TT∗/2 passes, with positive remaining diagonal blocks. Y = (√0.1,√0.9,0) gives M = 1.8, even with T proportional to its restriction. Even M < α alone is insufficient. For diag(0,2), Y = (√0.6,√0.4), M = 0.8 and R∗R = 0.96, so the proposed c₀ is −3.8. These examples extend by appending high diagonal modes. For τ = 0, L116 “this is f ⊥ Y” becomes an implication from f ⊥ Y, which suffices. The real T in the citation may be complex by the identical Hermitian proof. If a test fails, recertify a different span or threshold. A negative denominator gives no allowance.
* L118, “The rest is finite. ‖R‖_F² = Tr Y\*H²Y − Tr M², where the infinitely many rows of HY outside Y come from the Gram matrix P\*P and the tail of v, as in Proposition 1.” Read H² in the **form** sense, (HY)∗HY. Even for the free operator a column proportional to j⁻³ along one ray belongs to Dom H but need not belong to Dom H². Proposition 1 gives a projection identity, no algorithm for all these tails. For finite Y put U = (kinetic + v + W_σ)Y, B = hP∗Y. One needs
  \[
  U^*U+U^*PB+B^*P^*U+B^*(P^*P)B-M^2 .
  \]
  Include the mixed sums and the full local potential. For infinite Y one needs certified columns and their kinetic tails too. “Finite” describes the output matrix, not an exact finite sum. L118's simplex version gives **α − cS_max** as the guaranteed level or form threshold from tests at α and a common subspace. For a desired threshold raise every occurrence in the vertex tests. A varying Y does not generally have that common complement.
* L126, “For the upper end take γ_k = Y(k)g(k)Y(k)\* with 0 ≤ g ≤ 1 and ⨍Tr g = N”. Require measurable g, enough capacity and finite mean kinetic energy for a finite trial bound. The pointwise hypotheses do not ensure sufficient capacity or finite trial energy. Take ν below the spectrum, m = 1, N = 2. Or for N = 1 take a single free wave of index ⌈1/x⌉ near a zone coordinate x = 0, changing it on the null face. The complement is positive, R = 0 and the only filling has infinite kinetic energy. The residual integral can itself diverge, e.g. use equal superpositions of that wave and the zero wave. The trace inequality remains valid with an extended upper allowance. L126 uses ‖R‖², which must mean Frobenius squared here. An operator norm alone misses a factor up to m, as seen by taking many identical independent coupled two-level blocks.
* L130, “So Theorem 2 applies on a finer sub-mesh, s³ times as many points, at the price of eigenvalues of small matrices: loss 2c⟨S⟩n̄/s² with ⟨S⟩ that of the coarse mesh.” True for a single consistent compression and the corresponding uniform refined mesh, **not** a consequence for separate constant Y per arbitrary cell. At an interface there can be two values of M, even two sizes. For flat H = diag(−1,1,2), ν = 0 take m = 2, span the first and second modes on one side, and a slightly rotated first (towards the third) and the second on the other. The complement stays positive, the negative trace jumps. Choosing the smaller boundary value on both sides in a trapezoid rule misses order mesh spacing, exceeding a quadratic allowance. Use a conforming refinement and separate vertex copies per frame. With simplex volume weights w_D normalised to sum to one, replace grid averages of the vertex trace by Σ_D w_D Σ_i F_{Di}/4 and the residual count charge by
  \[
    2c\sum_D w_D\sum_i n_{Di}\,\langle t_i S_D\rangle_D
  \]
  with local shifted counts. For a general boundary cut recompute the moments. For the upper trial integrate g on its actual pieces, using centred cells for any second-order cancellation. A piecewise varying basis can also change the density within a piece. These qualifications affect the window cost projection, not Theorem 3.
* L269, “If levels n and n+1 are proved separate at every k, one n serves in all cells outside the Fermi surface, and m = n is allowed wherever the gap is wide.” A direct gap alone fails. Two bands d(k), d(k)+1 with d(k) = 2 cos k − 1/2, ν = 0, have mean filling one and regions with two occupied levels. There m = 1 cannot have positive complement. Require λ_{n+1} > ν with margin and complement control, or choose m locally. “Outside” must exclude entire pockets with too many filled levels if that is the intended meaning.

### Section 5 and the two orders

L142–145 give the correct arithmetic for v > 0. L147, “Each Fermi cell therefore loses O(h). Their share of the zone is O(h), so the total is O(h²), with a constant set by the Fermi surface.” As an upper order this needs hypotheses. As an obstruction to a better order it needs a **lower** estimate. L149, “The share O(h) assumes that the Fermi surface has finite area.” Require an O(h) tube volume, for example finitely many compact Lipschitz patches. Finite Hausdorff area alone is insufficient in general. Add to a surface a sequence of finite point grids in cubes of side 2⁻ʲ accumulating at a point, of spacing 2⁻⁵ʲ. At that mesh scale the tube volume is at least a constant times 2⁻³ʲ. The added compact set has area zero. A flat band at ν can also meet the entire zone. These are scope qualifications, not claims that Gaussian bands exhibit the point-grid example.

For the given ramp integration over [0,th] gives mean negative part vht²/2. The interpolant of the **clipped** corner values has mean vht/2. A constant occupation q costs, against the exact grand energy,
\[
 vh\,[t^2/2+q(1/2-t)] .
\]
Thus q = t is forced by the **cell** number and costs vht(1−t)/2. The free optimum is 0 for t < 1/2, 1 for t > 1/2, any q at equality, with loss vh min(t,1−t)²/2. With only a global number one fills by cell means, subject to ties. Even the free optimum loses order h on uniformly interior transverse cuts. Take the single fixed periodic dispersion cos(2πx) on [0,1] extended constantly in the other directions, ν = 0, half filling, L = 4j+2. Both sheets bisect cells. Taylor's formula gives the ramp loss with |v| = 2π up to O(h²) per cut cell in cell means, and a total of order h² there even allowing optimal constants. A half occupation meets the global number. For clipping interpolation this proves a cut-cell or absolute error obstruction, and for a scheme exact elsewhere also a signed one. Smooth-cell errors can cancel signed errors. For L divisible by four the cuts align and there is no such penalty. Tangencies, cuts approaching faces, adaptive alignment and interpolating **before** clipping are different cases. For a Lipschitz level the oscillation and hence the cell-mean clipping error on a cut cell are at most the Lipschitz constant times the diameter. The same estimate applies to the loss of any fixed occupation there since the cell contains a zero. Multiplication by the tube fraction gives the conditional quadratic upper order. The example rules out a uniform cubic guarantee for the stated coarse restrictions. It does not impose a universal quadratic asymptotic, or cover arbitrary schemes using corners.

L9 and L149's cubic claim for constant columns on Fermi cells requires the tube condition, fourth-order or comparable work elsewhere and the integral of the small trace handled accurately. It concerns the trace discrepancy, **not** charge repair, the density term or total certificate width. L151, “because the coupling between waves cancels most of the free-electron curvature S”, is an interpretation. The data alone do not isolate that cause. Even one uncoupled periodic free dispersion folded into bands can have cancellation between occupied interiors and cuts.

### B1. “ANY functional F[rho] of the density such that both infima are finite”

**Yes** in the common periodic ensemble setting. The transfers below preserve the density as an L¹ equivalence class. Both domains must allow the images of finite competitors, the linear traces must be defined (take finite kinetic energy as in (C)), and the same functional with the same per-cell conventions must be evaluated on that class. Extended values such as +∞ constraints are fine. No continuity, differentiability, convexity, attainment or common trial potential is needed. Avoid undefined ∞−∞. Infima finite suffices for subtraction under these conventions. LDA and GGA with well-defined domains based on ρ and its weak derivatives qualify, as do nonlocal density-only terms. With fixed primitive periodicity the assertion already holds. A projector-only constraint, extra k regularity or a moving basis is a different admissible set.

If “periodic boundary conditions” means minimising over **all** states on the large torus, one also needs equality to the primitive-periodic grid problem. For rHF, averaging over primitive translations proves it. For general F it can fail. For example on a doubled period use the extensive functional −A times the integral of |ρ(x+a₁)−ρ(x)| for a primitive vector a₁. It is translation invariant, bounded below at fixed mass, zero for primitive densities, and lowered arbitrarily far relative to them by increasing A at a fixed smooth symmetry-breaking trial density. A smooth orbital supported in alternate cells supplies such a state with suitable filling. Thus there is no unrestricted analogue of Lemma S.

**Other variables.** The density test works because b is a fixed periodic multiplier. The following are failures of a universal extension, with conventions specified.

1. Add a positive multiple of integrated kinetic energy density to the free model. In a cubic crystal with L = 1 and 0 < N ≤ 1 the grid can use the constant wave at zero cost. The infinite free kinetic infimum is strictly positive by Pauli filling of a ball. Scaling it violates the unchanged upper constant. Even the integral of this new variable changes under transfer.
2. For conventional unscreened exact exchange retain Hartree and omit the Coulomb zero Fourier mode on the finite torus. Exchange depends on pairs of fibres and on their momentum difference. Take a free cube of side a, L = 1, small pair number N. On this torus the periodic Green function is bounded below by −C/a by scaling (subtract a cut-off Coulomb singularity on the unit torus, leaving a smooth remainder). With spin duplication the Hartree plus Fock integrand against the Ry kernel is \(2d(x)d(y)-|γ(x,y)|^2\), where d is the one-spin diagonal. It is between 0 and 2d(x)d(y) by positivity. Hence E₁ ≥ −C' N²/a. In the continuum fill a ball of momenta of radius proportional to N^{1/3}/a. Its density is constant, Hartree vanishes and the energy is
   \[
      C_1 N^{5/3}/a^2-C_2' N^{4/3}/a ,\qquad C_1,C_2'>0.
   \]
   The second scaling follows by changing both momenta to unit-ball variables in the exchange integral with kernel |p−q|⁻², integrable and positive. For small fixed N then large a this violates the lower allowance O(N/a²). These are finite-energy problems. For example the infinite exchange integral per cell is controlled by integrating |γ(x,y)|²/|x−y|, using Cauchy–Schwarz and the three-dimensional Hardy inequality in the extended variable y, then γ² ≤ γ for the mass and kinetic traces per cell. If exchange is used alone, the same failure follows from the finite-torus estimate |X| ≤ C(N²/a + N^{3/2}√K) for kinetic trace K. Indeed use |γ|² ≤ d d', the bound C(1/a + 1/dist) on the kernel and the same Hardy estimate with a local cutoff for √d (its Dirichlet integral is ≤ K by Cauchy–Schwarz on orbitals). Thus E₁ ≥ −C(N²/a + N³), and a = N⁻¹ works. Different singularity corrections define different grid models.
3. A Hubbard term on occupations determined by the retained density is harmless. For **projected** occupations here is a plane-wave counterexample. Take Λ* = ℤ³, B = [−1/2,1/2]³, free kinetic energy, N = L = 1, and add the single-orbital Hubbard correction 6n(1−n) with n = ⟨u_k∗γ_k u_k⟩. Use u_k = e₀ for |k| < 0.45 and u_k = e_{(2,0,0)} elsewhere in B, extended covariantly. This is a legitimate orbital per cell with orthonormal lattice translates by the constant unit fibre norm (no short-range localisation assumption). The Γ-only state e₀ has n = 1 and zero cost. The proposed upper allowance is 2⟨|k|²⟩ = 1/2. For 0.1 ≤ n ≤ 0.9 the correction alone is ≥ 0.54. For n > 0.9 at least 0.9−4π(0.45)³/3 of the one-spin mass has momentum length ≥ 1.5. For n < 0.1 at most n of the mass is at momenta below 0.45. The one-spin kinetic energy is then at least
   \[
     0.36(1-n)-4π\int_{0.45}^{0.6}(0.36-r²)r²\,dr > 0.28
   \]
   since the momentum occupation is ≤ 1. Doubling gives a strict violation in all cases, even if Hartree is retained. The projected occupation uses a k-dependent test. This example concerns that class of corrections, not every model called Hubbard.

### B2. “with s concave, s(0) = s(1) = 0, at fixed T”

For **T ≥ 0 and finite free infima** in the natural ensemble problem the transfer inequalities hold with unchanged constants. For T = 0 omit the entropy. For T > 0 take s finite real on [0,1] and entropy as the nonnegative extended trace on finite-kinetic states. A state of infinite entropy and finite rHF energy would give infimum −∞. Thus finiteness of both infima excludes it, including for transferred states. Even if only finite-entropy competitors are initially allowed, a grid image with infinite entropy would contradict a finite grid infimum in rHF. Truncate its spectral expansions, retaining bounded kinetic trace and entropy tending to infinity. Restore the small mass deficit by mixing with a fixed finite-rank contraction of mean trace greater than N, with mixing weight tending to zero. The kinetic and Hartree energies stay bounded by the Sobolev estimate below, and Jensen keeps the entropy divergent along the sequence. A common positive spin factor on entropy changes nothing. The sign is essential to the argument.

For each hat average use an orthonormal eigenbasis of the averaged positive trace-class operator, including its kernel. For each basis vector scalar Jensen first in k, then in the spectral measure of the original γ, gives
\[
 s(\langle u,\widetilde γ u\rangle)\ge \int \langle u,s(γ_k)u\rangle\,dP(k).
\]
Sum by Tonelli and unfold. Measurability follows by Borel functional calculus and countable basis sums. No operator concavity is needed. The constant-cell transfer preserves the mean entropy exactly.

Concavity alone as a finiteness guarantee is **false**. Take s(x) = √x − x and occupations proportional to (1+|G|)⁻⁶ in a bounded zone, extended covariantly, adjusting finitely many entries for N > 0. The kinetic sum converges, the density is constant, and the entropy diverges logarithmically in 3D. Truncating the tail and restoring the missing mass in finitely many modes also drives both infima to −∞ with finite entropies. So merely requiring finite entropy of individual competitors does not rescue the claim. For Fermi–Dirac entropy the repair is automatic. Jensen on plane-wave diagonals p_G bounds Tr s(γ) above by Σs(p_G), and
\[
 s(p)\le b|G+k|^2p+\log(1+e^{-b|G+k|^2})
\]
for every b > 0 by scalar maximisation. The second sum is uniformly finite, and small b gives stability at each finite T. More generally use a summable uniform majorant for the suprema of s(p)−b|G+k|²p at sufficiently small b, or assume the needed finiteness directly.

### Section 6. Which endpoint can survive the cutoff?

L185, “For silicon the difference is six times the width at L = 32, so each interval holds for its own basis only, and a certificate needs a much larger basis than 12 Ry.” **False as a bound claim.** The difference of two discretisations does not prove either error. Even with exact arithmetic and a proved curvature, the two transfers leave the moving subspaces. Here and below “finite” means the continuum problem restricted at each k by the stated moving kinetic sphere. Denote it by E^K and the similarly restricted grid infimum by E_L^K.

| Quantity constructed in §6 | Infinite continuum E | Moving-cutoff continuum E^K |
|---|---|---|
| Grid dual value from truncated eigenvalues minus either loss | No general lower bound | No general lower bound |
| Actual finite grid trial energy plus the correct upper loss | **Upper bound** by embedding in the full space | No general upper bound |
| Printed floating endpoints as certificates | Neither certified | Neither certified |

**Lower.** At the grid the finite dual expression is a lower bound on E_L^K if evaluated correctly for that projected model. Ritz eigenvalues go **up**, hence Tr(H−ν)₋ and the shifted count can both be underestimated. Also E_L ≤ E_L^K is in the wrong direction for a lower bound. To compare to E^K, a continuum wave retained at k need not be retained at contributing corners, so the barycentric grid state need not be admissible there. Minimise in the full space with certified negative-trace upper bounds and count upper bounds, or for a finite-only comparison enlarge each corner space to include all contributing waves and redo the lower calculation.

**Upper.** Any actual truncated grid state, extended by zeros, is an admissible infinite-basis grid trial. Its true full-space energy is unchanged if all density modes are included. Constant extension then bounds E from above. An upper bound for E need not upper-bound E^K, because the same wave can leave the sphere inside a tile. For E^K restrict the grid trials to waves admissible on the entire corresponding tile or redo the transfer with a projection and bound all its errors. Alternatively, a *different*, frozen-per-tile continuum basis admits the corresponding upper trial. This alone supplies no lower theorem for that basis.

**Two explicit failures.** Use Λ* = ℤ³, B = [−1/2,1/2]³, L = 1, N = 1, local potentials, constant σ, cutoff **radius** R and usual Hartree. Let x denote the first spatial coordinate. Both grid losses are bounded independently of A > 0.

* Take R = 0.9, v = 2A cos x. At Γ only the zero wave survives, the grid dual at ν = 0 is zero. On a fixed positive-volume region near (1/2,0,0) both 0 and −e₁ survive. Fill their normalised difference there, the zero wave elsewhere. The potential contributes −A per spin on the region, kinetic and Hartree are bounded independently of A. Both E^K and E thus fall below the alleged lower end.
* Take R = 1.1, v = 2A cos(2x). At Γ the normalised difference of ±e₁ has energy 1−A per spin, the lowest for large A. Its density term is bounded independently of A. In the moving continuum the only possible coupling is this pair, requiring |k₁| ≤ 0.1 and zero transverse indices. There is at most one negative potential eigenvalue, −A, on a fraction at most 0.2 of the zone. Thus E^K ≥ −0.4A, whereas the grid upper construction is −2A+O(1). The infinite upper implication survives.

These examples also explain why no small observed change of basis is a proof. In the actual data, **if** the high-cutoff upper trial and its charge and density were validated, its Si L = 32 upper value near 6.26066 would already exclude the 12 Ry lower value 6.31093 for the infinite problem. I have no validated numerical comparison of those energies.

### Numerical labels, not changes to the mathematical constants

* L7, “With the constants computed in floats, the two ends are 9.7/L² Ry apart for silicon and 1.06/L² Ry for sodium.” These are the **n̄ = N** combined coefficients, not Theorem 1. The same error occurs in the README opening. Use 11.18 and 1.40 as approximate Theorem 1 coefficients or give the actual count formula. For Na L = 4 the primal lower loss even beats the count loss. At L = 32 the projected Na combined allowance under n̄ = N is about 1.034 mRy, versus 1.365 mRy with Theorem 1 alone. The Si counterparts are about 9.44 and 10.92 mRy. These exclude grid solution errors.
* L10, “Constant cells at the same L guarantee 0.15 Ry and 0.019 Ry.” Those are approximate **L = 8** table widths, while the immediately preceding sentence is about L = 16 (about 0.03784 and 0.00420 Ry). Neither table is guaranteed. L164, “'grid' is the lower bound of E_L”, requires the superscript K. L185, “The guaranteed losses do not depend on the cutoff, except through the count n̄.” This describes formulas using full-space constants and a supplied count. It does not validate their use with truncated levels.
* L162, “ν is chosen on each grid to make the lower end largest.” The weighted order statistic maximises the **unpenalised** grid dual and the Theorem 1 version, up to numerical tolerance. The Theorem 2 count jumps. For a single point with N = 1 and levels 0 and cS_max−ε and all others high, the code chooses ν = 0. For the listed meshes 2⟨S⟩ > S_max, so the combined expression pays 2cS_max there. At ν = −ε the second level is excluded by strict counting and the loss relative to the grid optimum is 2ε+2c⟨S⟩, smaller for small positive ε. Check both unshifted and shifted breakpoints for a true optimum. No change is needed to validate the inequality at any fixed ν. A separately chosen upper filling must pay its actual energy.
* L187, “'low' that of the lower end by Lemma 3, with c₀ from Lemma 4 with the computed level m+1.” There is a fallback to the exact **finite complement**. The code uses the sharper shifted-matrix bound of Lemma 3, not always its scalar last allowance. L232, “Lemma 4 can fail where Lemma 3 does not.” The example illustrates a very weak *positive* estimate, not a failure of the lemma. The cited 512 points are 8 representatives times 64 offsets with nonuniform orbit weights. No supplied result file allows an independent check of the claimed individual point.
* L235, “'true' is the exact corner interpolation minus the integral”. It is a difference from a subdivided vertex quadrature at a fixed ν in moving bases. “Guaranteed” there is the count charge alone, without the minimum with Theorem 1. Met cells are detected by sample counts. L222, “For sodium, where most cells meet the Fermi surface”, does not describe the finer frame rows. The flagged fractions at L = 8,12,16 are 0.46, 0.28, 0.20. The reported gain factors depend on L and the comparator.
* L254–257, “29 cells, 2.8·10⁶ small matrices” for L = 8 with sub-mesh 64. If all 29 use 64³ points, that is 7,602,176 matrices per pass, not 2.8 million. Specify further reductions if intended. A window width estimate formed by adding the two E columns also needs error for the sampled integral, charge and density, the complement and small-matrix curvature. The paper labels these costs estimates. I cannot validate the timings. L278, “No basis error at a real cutoff”, should read “No estimate of basis error”.

## Derivations and checks of the proofs

### Setting, citations, and Lemma 1

Use (C)'s measurable ensemble, replacing the helium data by the specified bounded self-adjoint local term and site-blocked nonlocal term. Use a real trigonometric σ of correct mass as in (C), or sufficient regularity for the identity and the bounded potentials below. “For every σ” does not licence undefined Coulomb forms. The Gaussian projectors and all their derivatives are locally square summable uniformly in k by Gaussian decay. The kinetic operator has common domain \(X=\{\sum(1+|G|^4)|f_G|^2<\infty\}\) and common form domain 𝒟. Bounded perturbations give closed lower-bounded forms and compact resolvent. On a bounded zone finite kinetic trace and mass imply finite mean H¹ squared norm of occupied orbitals with their weights, hence ρ ∈ L³ by Sobolev and the triangle inequality. This suffices for D. The finite grid works identically.

Shifting G by G₀ in the rows gives T_{G₀}P(k) times a diagonal site phase exp(iG₀·r_a), commuting with h. This proves covariance. Periodic multipliers commute with T, multiplication by a phase in position space. The potential W_σ pairs with ρ to give D(σ,ρ), so completing the square gives (1) with the full linear operator. The density and all one-body expectations contain the spin factor 2. In Ry kinetic is |G+k|², the Coulomb kernel coefficient is 8π/Ω with the **integral** density coefficients, and Hartree has its own 1/2. The trace constraint uses pairs, including N = 1/2 for Na. No extra spin factor belongs in n̄.

For Lemma S the inclusion of primitive states multiplies traces and Coulomb energy by the index. Conversely average the superperiodic state over the finite translation quotient. This deletes off-diagonal blocks between inequivalent folded momenta, keeps the number and linear energy, and deletes nonprimitive density Fourier modes at nonnegative cost saving. The remaining blocks unfold to a primitive state. A fixed primitive-periodic nonlocal operator is block diagonal too. On a finite L³-cell torus these blocks are exactly the grid fibres. This verifies the boundary-condition assertion with the same periodised interactions and zero-mode convention.

Write F(A) = Tr(A)₋, a positive sum. Testing against finite-rank contractions gives at most that sum by diagonalising A and attains it on its negative subspace for compact resolvent. Form traces on test vectors suffice. This proves convexity and order reversal and extends as needed to a bounded finite-rank comparison with infinite kernel. For f ∈ 𝒟 subtract \(c|k|^2\|f\|^2\) from the form of H(k). The kinetic quadratic cancels at coefficient 1 and the remainder is concave on every segment by the one-sided bound. Jensen proves Lemma 1 with the **minus** sign. For local potentials the subtracted form is affine, so no smaller loss works in that identity. The same argument on a fixed restricted subspace followed by min-max is precisely cited Lemma 6′. No absolute second-derivative bound is used.

### Theorem 1

Let d = |B|/L³. Use all translates of grid stars before reducing modulo Λ*. The hats are nonnegative, compactly supported and sum to one. Translation invariance by the fine lattice gives integral d for each. For the covariant extension of a finite-energy γ put
\[
 g_κ=d^{-1}\int_{\mathbb R^3}\phi_κ(k)γ_k\,dk .
\]
This is a trace-class integral by local integrability of Tr γ and measurability (equivalently take finite compressions and use separability). Positivity and the upper contraction bound follow by averaging. Translating both variables proves covariance. For a jointly translation-invariant scalar integrand a(κ,k) the precise unfolding is
\[
 \sum_{κ\bmod Λ^*}\int_{\mathbb R^3}\phi_κ(k)a(κ,k)\,dk
 =\int_B\sum_{κ\in Λ^*/L}\phi_κ(k)a(κ,k)\,dk .
\]
Split into B+G and replace κ by κ−G. Apply first to Tr γ_k and Tr(bγ_k), bounded in absolute value by a constant times Tr γ_k. This proves the number and equality of densities against **every** bounded periodic test, hence a.e. No approximation of the nonlinear term occurs. Use Tonelli for the kinetic diagonal, with |G+κ|² ≤ 2|G+k|²+2|κ−k|² on bounded stars. For the remaining bounded terms use trace domination. Unfolding with H₀(κ) and using Lemma 1 on the positive-weight eigenvectors of γ_k (in 𝒟 a.e. by finite kinetic trace) yields
\[
 E_L\le \mathcal E(γ)+2c\langle S\operatorname{Tr}γ\rangle
 \le \mathcal E(γ)+2cNS_{\max}.
\]
Take an infimum. Equal hat masses, not necessarily identical stars, suffice.

**Why a mean generally fails, even for the infima.** Fixed fibre rank N would give a mean, but a trace concentrated at deep mesh holes need not. Here is a smooth example within the separable form, without imposing a particular GTH table. Use reciprocal lattice ℤ³, fine spacing 1/L, the standard path triangulation of cubes and p = (1,1,1)/(2L), r = |p|. Then S_max = r², ⟨S⟩ = 2r²/3. In momentum q use
\[
 w(q)=-g(5r^2-|q-2p|^2)
\]
where g is a smooth convex rounding of the positive part, zero below −ε, equal to the identity above ε and with 0 ≤ g' ≤ 1. For example convolve the positive part with an even normalised bump proportional to exp(−1/(ε²−t²)) on |t| < ε. Its square root extends smoothly at the flat end (the integral and its derivatives have the same exponential there up to powers of the distance). Take ε ≪ r². For large L the support has diameter < 1. Thus a single origin column with F = √(−Ωw), h = −1 gives exactly the diagonal w(G+k), at most one row being nonzero. Its Hessian is ≤ 2I, so c = 2. In the well the total dispersion is \(2|q-p|^2-3r^2\), outside it nonnegative apart from a transition bounded below by −2ε. The grid minimum is −r², the continuum minimum −3r². Diagonal plane-wave fillings have uniform density, so Hartree vanishes and cannot improve the minima. As N ↓ 0 the energies divided by 2N tend to these minima by filling arbitrarily small neighbourhoods (fractional grid filling). The difference E_L−E per electron tends to 2r² = cS_max, strictly exceeding c⟨S⟩. This is a worst-case necessity. It even extends to fixed N. Take many distinct centres p_i = p+G_i congruent to p. Replace the wells by −g(|q|²+2cr²−c|q−p_i|²), one column each. For a fixed finite list and sufficiently large c their supports are disjoint balls of radii approaching √2 r with centres approaching p_i. Each diameter is < 1, and the Hessian bound is 2(c−1)I. The lowest grid level is −cr² while on balls of radius r/3 about the centres the energy is at most −2cr²+cr²/9. Choose enough centres for those balls to accommodate N using different G rows at the same k. This still beats the mean replacement. Neither example is a prediction for the named materials.

**Reverse transfer.** Extend grid operators covariantly and tile by κ+𝒞. Take g_κ on each tile in the unfolded coordinates. Resolve faces by a translation-equivariant tie rule or disregard them a.e. This is measurable and covariant because a reciprocal translation takes the whole tile to its translated copy with transformed operator. Integrating one tile per residue gives the number and density exactly as before and finite kinetic trace by the reverse quadratic estimate. Pair δ with −δ about the **same** κ. Concavity of the curvature-subtracted expectation bounds the averaged nonlocal increment by C₂|δ|²/2 times the vector norm squared. The kinetic increment averages to |δ|². Nothing identifies κ with −κ and no inversion symmetry of the crystal or state is required. Even a centred tiling of zero first moment suffices by Jensen. Infimising gives E ≤ E_L+2Nc⟨|δ|²⟩. Both transfers work for L = 1.

### Mesh computation

Use b = 4π/(aL), since the dual of direct fcc has integer equal-parity coordinates in units 2π/a and that of direct bcc has even coordinate sum. In units b use path tetrahedra following the six permutations of three basis vectors in every primitive parallelepiped. This is sorting fractional coordinates, so opposite faces match and every vertex star is a translate. Include a fourth vector equal to minus the sum.

* Dual bcc has superbase (±1,±1,±1)/2 with sign product positive. Four cycle edges have square 3/4 and both diagonals square 1. The mean S is 5/20. A circumcentre is (1/2,1/4,0) for steps (+++),(+−−),(−+−) divided by two. It is inside, with equal barycentrics. Thus S_max = 5/16 using S = circumradius² minus squared distance to the centre.
* Dual fcc uses (1,1,0), (−1,0,1), (1,−1,0), (−1,0,−1) divided by two. Four cycle edges have square 1/2. Of the six paths two give regular tetrahedra, four have one diagonal of square 1 and the other of square 1/2. The means are 3/20 and (7/2)/20 by ⟨t_i t_j⟩ = 1/20 for distinct indices. The total is 1/6. Regular circumradius squared is 3/16, and in the others the midpoint of the long edge gives 1/4. This is a consistent split of the octahedra. Full cubic rotation invariance of that split is unnecessary.

For the Voronoi moments work in x ≥ y ≥ z ≥ 0. The nearest planes impose x ≤ 1/2, x+y+z ≤ 3/4 for bcc, and x+y ≤ 1/2 for fcc. Farther planes are redundant by the maximal radius at the vertices. For bcc cone the triangles XUW, LKW, LUW from zero, where X=(1/2,0,0), U=(1/2,1/8,1/8), W=(1/2,1/4,0), L=(1/4,1/4,1/4), K=(3/8,3/8,0). For fcc cone the triangle (1/2,0,0),(1/4,1/4,0),(1/4,1/4,1/4). Weight by absolute determinants. On each cone tetrahedron with nonzero vertices v_i the mean of |δ|² is \((\sum |v_i|^2+|\sum v_i|^2)/20\). This gives 19/128 and 3/32. All six results acquire a factor b².

### Theorem 2

Apply (1), drop the positive square and subtract ν at fixed mean trace. At each k, order reversal and convexity give
\[
 F(H(k)-ν)\le \sum_i t_i F(H(k_i)-ν-cS(k)).
\]
A level's extra contribution is between zero and cS times the indicator of λ < ν+cS_max, with equality at the threshold contributing **zero extra**. The shift is inside the comparison, not in the unshifted grid trace. Both ∫φ_κ and ∫φ_κ S are independent of κ by fine-grid translations and are d and d⟨S⟩ by unfolding. This yields the stated bound with grid mean count including multiplicities. Equal hat masses alone would not justify the second equality. With other meshes retain the two sets of weights, or upper-bound them. The alternative local-potential argument testing the negative projector at k also works, with c inserted for general curvature. The first inequality needs positivity of D, in contrast with Theorem 1.

### Lemmas 3–5 and Theorem 3

For f = Ya+w in 𝒟, Y in Dom H makes R an actual Hilbert-space matrix of columns and w a form vector. The off-diagonal form is 2 Re ⟨w,Ra⟩. Complete the square against c₀‖w‖², leaving the compression M−ν−R∗R/c₀ as a lower comparison, zero on the complement. No domain condition on Ra beyond ℓ² is needed. Testing only on Y gives the other direction. Removing a positive matrix B from a finite Hermitian matrix can increase F by at most Tr B by the contraction formula. This gives all three inequalities, including the Frobenius norm with **all** rows. No statement about individual eigenvectors through a crossing is needed.

For Lemma 4 fix t in Ya+tw. The maximum of the shifted form over a occurs at \(a=t(β-M)^{-1}R^*w\) with value
\[
 |t|^2\{\langle w,(H-β)w\rangle+\|(β-M)^{-1/2}R^*w\|^2\}.
\]
If the braces are negative, then w ≠ 0 and the form is strictly negative on every nonzero vector of this (m+1)-space, including t = 0 by M < β. This contradicts min-max even at λ_{m+1}=β. The advertised norm subtraction follows. The operator norm is computable from the m-dimensional matrix with R∗R sandwiched by the inverse square roots.

For Lemma 5 use the **vertex part** of cited Lemma 7 with v including W_σ. Its η,ζ split follows by weighted Cauchy–Schwarz separately on the two positive forms. The Q block then costs at worst r, leaving strictly positive X_Q−b−α−r, denoted d_Q here. Squaring away the local cross term costs \(v_{\mathcal P Q}v_{Q\mathcal P}/d_Q=((v^2)_{\mathcal P\mathcal P}-v_{\mathcal P\mathcal P}^2)/d_Q\). On I, A ≥ a > 0, and
\[
 B^*A^{-1}B=X^*B+B^*X-X^*AX+(B-AX)^*A^{-1}(B-AX).
\]
The last term is bounded above by the stated scalar Frobenius estimate. Thus W ≥ 0 ensures the full shifted form is nonnegative wherever T∗f_J = 0. Only the codimension sees the number of columns. For supported Y and T = τY this gives c₀ = α−ν directly. For general T it gives the level bound by min-max. All auxiliary inequalities in Lemma 7 are required. No condition at ν or filling index is hidden here. In the general note Proposition 1 really does assume an indirect separator, through H1ν and H3ν, and uses \((1-YY^*)HY=(1-YY^*)(HU-UX)S^{-1/2}\). That identity alone imposes no separator. The weighted matrix there is β minus the shifted Ritz matrix, not simply distance to ν.

Theorem 3 follows by integration. On a measurable finite or countable partition, measurability of HY follows by coordinate truncation of the kinetic term and strong measurability of the bounded terms. Hence so do measurability of the small matrices and their negative traces. The true negative trace is uniformly bounded by comparison to the free operator shifted by a constant. Formula (1) gives exactly the stated trial energy with the qualifications above.

### Proposition 6

For the stated smooth Gaussian model fix k⁰ and enclose a whole lowest cluster of m levels by a contour ending in a strict step with λ_{m+1} > ν. Such steps exist arbitrarily high by compact resolvent. As maps X → ℓ² the fibres are smooth, including the nonlocal product by the uniform Gaussian estimates. The resolvent on the contour maps ℓ² to X boundedly by graph norm equivalence. A Neumann expansion gives smooth dependence in that norm locally, hence so does the contour projector Π. Shrink the neighbourhood to preserve positive margins at the step and above ν, and bound the first two derivatives on its closure. A finite cover of the closed zone, with a Lebesgue number, places each sufficiently small cell in one such neighbourhood. Choose its m there. A **single** uniform m is not asserted. Only finitely many ranks and bounds occur.

At centre k_c choose any orthonormal eigenbasis U of the cluster. Exact columns Π(k)U are close to U in X and full rank. Taylor approximate by U or by U+Π′(k_c)[k−k_c]U. The errors in column graph norm are O(h), O(h²), respectively. Multiplication by the inverse square root of the near-identity Gram matrix is smooth, preserving both estimates against the orthonormalised exact frame. This is a precise meaning of convergence of spans. The map Y ↦ (1−YY∗)H(k)Y is locally Lipschitz in those column norms uniformly here and vanishes on the exact frame. M also converges, so the inverse step in Lemma 4 stays bounded using β = λ_{m+1}(k), and c₀ has a uniform positive lower bound. Square and integrate. Internal degeneracies do not enter. Mere relative boundedness of differences would not by itself supply the Taylor estimate. If only scalar upper curvature were assumed for a general model, add appropriate operator regularity, e.g. C² from X to ℓ², to this proof.

### Independent small-model tests (floating point)

Before opening the authors' code I used a standard-library Python test with seed 129. In 100 periodic two-level cases I used H = xI+dσ_z+bσ_x with x,d separate sine/cosine first harmonics, b a sine and second cosine, coefficients of scales 0.01, 1, 50, including zero matrices and crossings. The interaction was U⟨Tr σ_zγ⟩² for U = 0.05,1,10. I maximised the scalar dual by 54 ternary steps (fill H+Uyσ_z globally, subtract Uy²), using L in {1,2,3,5,7}, N in {1/4,1/2,1,5/4,7/4}, and a 128L comparison grid. This dual is exact in the finite ensemble by convex minimisation and the supporting tangent at its optimum. I bounded curvature by summing harmonic amplitudes times frequency squared, with the kinetic allowance retained. Largest ratios to the lower, upper and shifted-count trace allowances were 0.265, 0.323, 0.199. The count allowance improved on the maximum allowance in only 32 cases. For free 1D plane waves of reciprocal spacing 1, L = 1 through 12 and eight fillings between 0.1 and 2.25, exact continuum E = N³/6, the largest two ratios were 0.69346 (rounded up) and 1 within 3·10⁻¹⁴. For 10,000 real two-by-two blocks at ν = 0 with first coordinate Y, positive second diagonal, couplings in [−3,3] and every fourth first diagonal zero, no Lemma 3 violation exceeded 4·10⁻¹⁵. All 9,562 trials satisfying β > M with β drawn up to one below λ₂ passed the form estimate of Lemma 4. These are tests, not proofs or exhaustive searches.

## Independent numbers and a curvature certificate

The mesh table reports means and maxima multiplied by L². I used the stated a and 0.529177210903 Å per bohr as in the input, giving a_Na = 8.1080589103 bohr. My mesh code enumerated the six path simplices using rational coordinates, solved for the circumcentres and integrated the Voronoi tetrahedra by determinant weights.

| Quantity | Si note | Si recomputed | Na note | Na recomputed |
|---|---:|---:|---:|---:|
| Ω | 270.01 | 270.011394 | 266.51 | 266.514407 |
| b² L² | (4π/a)² | 1.500116564 | (4π/a)² | 2.402071537 |
| ⟨S⟩ L² | b² L²/4 | 0.375029141 | b² L²/6 | 0.400345256 |
| S_max L² | 5b² L²/16 | 0.468786426 | b² L²/4 | 0.600517884 |
| ⟨\|δ\|²⟩ L² | 19b² L²/128 | 0.222673552 | 3b² L²/32 | 0.225194207 |
| C₂, sample | 2.0424 | 2.042449923 | 1.3856 | 1.385634266 |
| c, sample | 2.0212 | 2.021224961 | 1.6928 | 1.692817133 |
| Theorem 1 width × L², sample | 11.18 | 11.18076935 | 1.40 | 1.39777957 |
| With n̄ = N in Theorem 2 | 9.66 | 9.66473283 | 1.06 | 1.05892392 |

Using only the note's printed C₂ gives Theorem 1 coefficients 11.18063127 and 1.39776543. These widths compare infima. They contain no error for computing the grid infimum. The formulas are \(2Nc(S_{\max}+\langle|δ|²\rangle)L²\), or replace \(NS_{\max}\) by \(\min(NS_{\max},\bar n\langle S\rangle)\) for the combined allowance on the common dual expression. Numerical decimals in the tables are rounded to nearest unless specified.

### Independent sampling (float)

I used real-space Gaussian products with Poisson summation, retaining image distances through 9 bohr for Si and 13 for Na. I used the s and p radii and h entries below, and the two sites at ±a(1,1,1)/8 for Si. Rotate z to the test direction, including the complete p triplet. For each pair of columns integrate the two shifted polynomials in the product Gaussian by ordinary normal moments. For example with means A,B of the two shifted coordinates and common centred variance v, \(m_{ij}=A m_{i-1,j}+v[(i-1)m_{i-2,j}+j m_{i-1,j-1}]\). Multiply the three coordinate results and the Gaussian overlap, sum with phases exp(ik·d) over the displacement vectors d. Gauge or conjugate phase choices giving the same spectrum are immaterial. I formed the 15 or 30 column complex Gram matrix, used Cholesky and bisected its reduced Hermitian eigenproblem by positive-definiteness tests.

I tested the [111] direction at Γ and at (1,0,0), (1/2,1/2,1/2), (1/2,1/2,0), (1,1/2,0) in units 2π/a, [001] at Γ, and 1,024 normal random triples of momenta with independent normalised Gaussian directions per material (C++ mt19937 seed 141). I found ranges [2.0424484304, 2.0424499228] for Si and [1.3854894783, 1.3856342658] for Na. Both largest values were at Γ along [111]. The isolated-site values were 2.0424483868 and 1.3855617238. These samples do not establish the maximiser. The displayed four-decimal note values, if used literally, lie **below** my sample maxima. This need not be true of the unrounded stored values.

### Uniform proof, including how much sampling could miss

Here are independent, deliberately conservative **proved upper choices**. The lower column bounds the best positive curvature at **every** k and unit direction (optimised over f), so even one exact full-basis sample in any direction misses the global supremum by at most the indicated spread. A truncated or numerically inaccurate eigenproblem needs its own error control.

| Model | Uniform lower | C₂ upper | Max spread | Upper minus my largest float |
|---|---:|---:|---:|---:|
| Si | 2.042437 | **2.042460** | 0.000023 | ≈ 0.00001008 |
| Na | 1.38509 | **1.38603** | 0.00094 | ≈ 0.00039573 |
| Ar | 1.9124495 | **1.9124496** | 0.0000001 | — |

The last column compares numbers. It is not a rigorous lower enclosure of a sampled eigenvalue. In a generic model a finite sample alone supplies no upper error, since smooth narrow curvature peaks can avoid it.

| With the proved upper C₂ | c | Theorem 1 lower loss × L² | upper loss × L² | width × L² | combined if n̄ = N |
|---|---:|---:|---:|---:|---:|
| Si | 2.02123 | 7.58020151 | 3.60059572 | 11.18079722 | 9.66475692 |
| Na | 1.693015 | 1.01668579 | 0.38125717 | 1.39794296 | 1.05904769 |

Using π < 3.141592654 for an outward choice, take widths 11.18080/L² and 1.39795/L² Ry. Theorem 2 requires **recounting** at the raised shift.

#### Reduction and exact inputs

Use a unit-norm s Gaussian \(g_r=(πr²)^{-3/4} e^{-|x|²/(2r²)}\). In order, the five real functions are
\[
 g_s,\quad \frac{2|x|²}{\sqrt{15}s²}g_s,\quad
 \frac{\sqrt2}{p}(x_1,x_2,x_3)g_p .
\]
Here s,p denote radii. My inputs are the following finite decimals, with **twice** the last four entries used in h (s block 11,12,22 then common p diagonal).

| model | s | p | h₁₁/2 | h₁₂/2 | h₂₂/2 | h_p/2 |
|---|---:|---:|---:|---:|---:|---:|
| Si | .42273813 | .48427842 | 5.90692831 | −1.26189397 | 3.25819622 | 2.72701346 |
| Na | .66110390 | .85711928 | 1.84727135 | −.22540903 | .58200362 | .47113258 |
| Ar | .31738081 | .35161921 | 10.24948699 | −2.16984522 | 5.60251627 | 4.97880101 |

For Ar take a = 10.04. Use Z with columns the lattice Fourier samples of zʲ times these functions, j = 0,1,2 in that order, normalised by Ω⁻¹ᐟ² and with the site phase. The z coordinate is along the direction. The p basis can be rotated since h is scalar there. Directional differentiation gives −iZ₁ and −Z₂. Thus
\[
 V''=Z M Z^*,\qquad M_{11}=2h,\quad M_{02}=M_{20}=-h,
\]
other blocks zero, indices starting at 0, repeated independently per site. Nonzero spectrum is that of \(G^{1/2} M G^{1/2}\), G = Z∗Z. In the cited argon proof, rephasing odd columns by i makes G real. It leaves M unchanged and does not alter nonzero central overlaps. The Poisson bound there follows by inserting the weighted Gaussian norms, since |x|²+|x+d|² ≥ |d|²/2. Its fcc shell count is sufficient. Thus the scope of that proof is correct. I verify its final number below without using its ball implementation.

For positive definite G the largest positive eigenvalue is the maximum of \(v^*Mv/(v^*G^{-1}v)\) on positive numerators. It is monotone in G despite indefiniteness of M. It suffices to sandwich G by two **one-site** matrices repeated on the diagonal, then test each by congruence. This also controls silicon's intersite interference.

#### Bounds on the Gram matrix

Poisson summation of the Gaussian correlations writes each block as a sum of overlaps of zʲ times the projectors at displacements d = lattice vector plus the site difference, with phases of modulus one. The zero displacement occurs only on the same site. Group the five columns as s₁, s₂, p at each j, treating a p coefficient as a three-vector. The radius r, polynomial degree before zʲ, and positive normalisation factor C in each group are
\[
 (s,0,1),\quad(s,2,2/(\sqrt{15}s²)),\quad(p,1,\sqrt2/p).
\]
Use the group degree n = degree + j. For a pair i,l put u = r_i², w = r_l², t = u+w, v = uw/t, y = |d|². The product Gaussian gives a scalar overlap factor \((2r_i r_l/t)^{3/2} e^{-y/(2t)}\) and a normal of covariance vI with displaced means of squared lengths u²y/t² and w²y/t². Write P_n(b,v) for the 2n-th radial moment with squared mean length b. Obtain it by differentiating \((1-2vz)^{-3/2}\exp(bz/(1-2vz))\) at zero. In particular P₀ = 1, P₁ = b+3v and
\[
 P_n=(b+(4n-1)v)P_{n-1}-2(n-1)(2n-1)v²P_{n-2}.
\]
Use |z| ≤ |x| and |a·x| ≤ ‖a‖ |x| on the p group, then Cauchy–Schwarz. The absolute bilinear overlap per unit group norms is at most
\[
 A_{il}(y)=e^{-y/(2t)}
 \sqrt{(2r_i r_l/t)^3 C_i² C_l² P_{n_i}(u²y/t²,v)P_{n_l}(w²y/t²,v)} .
\]

Sum this over nonzero displacements from one site to **all** sites. For y = j d₀² the shells through j = 16 are

| model | d₀ | (j, multiplicity) |
|---|---|---|
| Na | a/2 | (3,8), (4,6), (8,12), (11,24), (12,8), (16,6) |
| Si | a/4 | (3,4), (8,12), (11,12), (16,6) |
| Ar | a/2 | (2,12), (4,6), (6,24), (8,12), (10,24), (12,8), (14,48), (16,6) |

These follow by counting triples of squared length j with equal parity for Na, even sum for Ar, and equal parity with sum 0 or 3 mod 4 for Si (0 or 1 for the opposite site). Beyond 16 add 10⁻²⁰ to **each** group pair. Indeed y ≤ 26j, v < 1, n ≤ 4. By the eighth moment of a centred standard normal vector (945) and (a+b)⁸ ≤ 128(a⁸+b⁸), each moment is ≤ 10⁸j⁴. The product of C factors is < 30, and y/(2t) ≥ 5.5j. Even \(\sum_{j\ge17}27j²\,10^{10}j^4 e^{-5.5j}<10^{-20}\) by the first term and ratio. Denote the resulting sums by A_il without argument.

Take weights W = (10,10,1, 1,1,50, 10,10,1). The diagonal error allowance for group i is Σ_l A_il W_l/W_i by \(2ab≤a²W_l/W_i+b²W_i/W_l\) and symmetry, valid also across the two sites. Repeat the p allowance on each of the three components. In the following table I have rounded **up**, including 10⁻¹³ per group for rounding the central matrix. Each triple is in group order.

| model | j = 0 | j = 1 | j = 2 |
|---|---|---|---|
| Na | 1.05e−6, 1.02e−5, 3.23e−3 | 2.90e−5, 3.16e−4, 2.50e−4 | 8.56e−6, 1.03e−4, 5.03e−2 |
| Si | 1.84e−8, 2.24e−7, 1.77e−5 | 3.68e−7, 4.89e−6, 8.52e−7 | 7.73e−8, 1.12e−6, 1.07e−4 |
| Ar | 1e−12 each | 1e−12 each | 1e−12 each |

#### Reproducible rational checks

Here is my finite check recipe, including the rounding rules so that the proof does not depend on trusting a floating-point eigensolver. I ran this with Python integers and fractions.

* For each shell radical in A use \((1+\lfloor\sqrt{\lfloor10^{30}x\rfloor}\rfloor)/10^{15}\) for √x. For exp(−x) start at 1/(1+x/2²⁸), round **up** to units of 10⁻³⁵ and square 28 times rounding up after each. This bounds the exponential by log(1+t) ≤ t. Sum with the tail and weights above. The resulting nine entries plus 10⁻¹³ are below the displayed diagonal Δ.
* For the one-site central G₀ use the same product factor with y = 0. Round just \(\sqrt{(2r_i r_l/t)^3 C_i² C_l²}\) **down** to units of 10⁻¹⁵. Multiply by the centred Gaussian polynomial expectation. Explicitly, let d be the sum of the two z powers including one extra for each p_z, and q the number of s₂ factors. Odd d gives zero. A transverse p_x or p_y gives zero unless paired with the same transverse component. With no transverse factors use \(P_{q+d/2}(0,v)/(d+1)\), and for a transverse pair use \(P_{q+d/2+1}(0,v)/((d+1)(d+3))\) by spherical averaging. These factors are < 6 (for order 4 both radii are s). Hence 15 entries per row cost < 10⁻¹³ in operator norm. Call the rational result G₀ʳ. The full Gram is between repeated copies of \(G_\pm=G₀ʳ\pm Δ\).
* In the order j outermost, then s₁,s₂,p_x,p_y,p_z, check G_± and \(K(x,G)=xG-GMG\) by unpivoted rational elimination. At pivot i update every trailing entry by subtracting \(a_{ji}a_{ik}/a_{ii}\). The upper test uses x equal to the proved C₂ above with G_+, the lower test the uniform lower with G_−. Some check values follow. For the last column a negative pivot suffices.

| model | min pivot G_+ | min pivot G_− | min pivot K upper | pivot 12 of K lower |
|---|---:|---:|---:|---:|
| Na | .0154477 | .0130643 | .000489126 | −.000678333 |
| Si | .000757611 | .000753381 | 2.80223e−6 | −1.88970e−6 |
| Ar | .000138736 | .000138736 | 5.35689e−8 | −7.28901e−8 |

Thus both Gram comparisons are positive definite and the upper K is positive definite, while the lower K has a negative direction. Congruence by G⁻¹ᐟ² and monotonicity prove the claimed bounds for all directions and momenta. This argument requires exactly the projector, phase and unit conventions specified above. It does not certify any self-consistent density or plane-wave energy.


<details>
<summary>Standalone Python check of the shell allowances and the six rational matrix tests</summary>

The script uses only the standard library. Run with assertions enabled. The variable `c2` below stores the squared Gaussian normalisations, distinct from the curvature bound.

```python
from fractions import Fraction as Q
from math import isqrt
from functools import cache

def moment(n, b, v):
    if n == 0:
        return Q(1)
    if n == 1:
        return b + 3*v
    return ((b+(4*n-1)*v)*moment(n-1,b,v)
            - 2*(n-1)*(2*n-1)*v*v*moment(n-2,b,v))

def root(x, up=False):
    t = 10**15
    return Q(isqrt(x.numerator*t*t//x.denominator) + int(up), t)

@cache
def exponential_upper(x):
    t = 10**35
    a = 1/(1+x/2**28)
    n = -(-a.numerator*t//a.denominator)
    for _ in range(28):
        n = (n*n+t-1)//t
    return Q(n,t)

def overlap(i, j, y):
    a, b = i%5, j%5
    u, w = r[a]**2, r[b]**2
    t = u+w
    v = u*w/t
    factor = (2*r[a]*r[b]/t)**3 * c2[a]*c2[b]
    if y:
        n = [0,2,1,1,1]
        fi = moment(i//5 + n[a], (u/t)**2*y, v)
        fj = moment(j//5 + n[b], (w/t)**2*y, v)
        return exponential_upper(y/(2*t))*root(factor*fi*fj, True)
    transverse = a in (2,3) or b in (2,3)
    d = i//5 + j//5 + (a == 4) + (b == 4)
    if d%2 or (transverse and a != b):
        return Q(0)
    order = d//2 + (a == 1) + (b == 1) + transverse
    angular = (d+1)*(d+3) if transverse else d+1
    return root(factor)*moment(order,0,v)/angular

def curvature_matrix(i, j):
    if i//5 + j//5 != 2:
        return Q(0)
    a, b = i%5, j%5
    entry = h[a+b] if max(a,b)<2 else (h[3] if a==b else Q(0))
    return (4 if i//5 == 1 else -2)*entry

J = range(15)
def matrix(f):
    return [[f(i,j) for j in J] for i in J]

def product(g, f):
    return matrix(lambda i,j: sum(g[i][k]*f[k][j] for k in J))

def pivots(g):
    a = [row[:] for row in g]
    for i in J:
        pivot = a[i][i]
        yield pivot
        for j in range(i+1,15):
            for k in range(i+1,15):
                a[j][k] -= a[j][i]*a[i][k]/pivot

cases = [
    ('Na', Q('4.2906')/Q('0.529177210903')/2,
     '.66110390 .85711928 1.84727135 -.22540903 .58200362 .47113258',
     {3:8,4:6,8:12,11:24,12:8,16:6},
     '1.05e-6 1.02e-5 3.23e-3 2.90e-5 3.16e-4 2.50e-4 8.56e-6 1.03e-4 5.03e-2',
     '1.38603','1.38509'),
    ('Si', Q('10.26')/4,
     '.42273813 .48427842 5.90692831 -1.26189397 3.25819622 2.72701346',
     {3:4,8:12,11:12,16:6},
     '1.84e-8 2.24e-7 1.77e-5 3.68e-7 4.89e-6 8.52e-7 7.73e-8 1.12e-6 1.07e-4',
     '2.04246','2.042437'),
    ('Ar', Q('10.04')/2,
     '.31738081 .35161921 10.24948699 -2.16984522 5.60251627 4.97880101',
     {2:12,4:6,6:24,8:12,10:24,12:8,14:48,16:6},
     '1e-12 '*9, '1.9124496','1.9124495')
]
for name, step, params, shells, diag, upper, lower in cases:
    s, p, *h = map(Q,params.split())
    r = [s,s,p,p,p]
    c2 = [Q(1), 4/(15*s**4)] + [2/p**2]*3
    delta = list(map(Q,diag.split()))
    groups = [0,1,2,5,6,7,10,11,12]
    weights = [10,10,1,1,1,50,10,10,1]
    for i, wi, allowance in zip(groups,weights,delta):
        charge = Q('1e-13')
        for j, wj in zip(groups,weights):
            bound = Q('1e-20') + sum(count*overlap(i,j,k*step**2)
                                      for k,count in shells.items())
            charge += bound*wj/wi
        assert charge < allowance
    M = matrix(curvature_matrix)
    for sign,x in [(1,Q(upper)),(-1,Q(lower))]:
        G = matrix(lambda i,j: overlap(i,j,0) +
                   (sign*delta[3*(i//5)+min(i%5,2)] if i==j else 0))
        B = product(product(G,M),G)
        K = matrix(lambda i,j: x*G[i][j]-B[i][j])
        assert min(pivots(G)) > 0
        assert sign*min(pivots(K)) > 0
    print(name, lower, upper)
```

</details>

## Audit of the supplied programs

This is a source audit with independent arithmetic checks. The copied scripts import missing shared implementations. I did not fetch them. Python here also lacks NumPy. I used standard-library Python and my own C++ for the computations above. The table-level findings below do not rely on running the missing code.

### Grid, occupations and fields

* `nogap.py` 102–112 builds a real symmetric kinetic + convolution + PhPᵀ matrix in a k-dependent ball. Real arithmetic is appropriate in centred inversion-symmetric gauges for these crystals, with real harmonics and channel phases removed. It is not general complex code. Shapes, GTH transforms, units in `c.beta`, grid generation, FFT density normalisation, symmetries including glide signs, and how `c.W` depends on `c.rho` are in missing imports. The local constants in the visible inputs are in Ha. My curvature calculations independently double h for Ry.
* 134–149 uses orbit sizes divided by their sum for one representative per star, and sums the density with the same weights, then symmetrises and cuts it. For a correct symmetry action this implements unfolding the star (and, if needed, averaging over its stabiliser). For a non-invariant choice within a degeneracy one can use the symmetrised ensemble. The trace, linear energy and symmetry operation on the density must be consistent. `orbit_map` 258–263 assumes that `base.grid` orders representatives by increasing minimum flattened C-order index of each complete group orbit and that `images` provides the whole action. The scripts do not verify that match.
* Independent full-cubic orbit counts for both lattices at L = 4,8,16,32,64,100 were **8,29,145,897,6273,22776**, confirming the reported counts where given. I counted integer triples x ≥ y ≥ z ≥ 0 in units b/2, with x ≤ L, x+y+z ≤ 3L/2 and equal parity for dual bcc, or x+y ≤ L and even sum for dual fcc. For bcc identify sorted reflected complements (L−z,L−y,L−x) on the diagonal boundary. This checks counts, not the hidden star weights or order.
* 115–121 sorts with multiplicities given by the weights and chooses the first crossing of N−10⁻¹². It shares a fraction over an absolute 10⁻⁶ Ry band. On the tabulated dyadic grids the weights can be exact binary fractions. The final division generally cannot. Near ties are not exact ties. The use of `levels < nu - width` and `abs(levels - nu) <= width` can even differ at rounding boundaries. For levels 0 and 5·10⁻⁷ at a single point and N = 1 this fills half of each rather than the lower one. L247's grid value remains the dual at ν. L253's upper value omits the resulting **nonnegative** linear excess, 5·10⁻⁷ Ry in this example. With exact charge and grouping confined to the stated tolerance, the excess is at most 4N·10⁻⁶ Ry by comparing to an exact fill. I cannot tell whether any row has a nonzero excess. Sum the actual weighted occupied eigenvalues and use exact feasible occupations for certification.
* 124–172 uses Fermi smearing only to make σ, on ceil(N)+5 bands, dropping occupations ≤ 10⁻¹² in the density, mixing, cropping and stopping at a Coulomb difference tolerance. This makes an approximate trial field. Tails, trace and the zero mode need separate treatment since the Coulomb seminorm cannot check mass. A cached density bypasses recomputation, with name, cutoff and M in the key but not T or tolerance. No smearing enters the later grid dual. 233,249 use precisely ½ times `dual2` of σ and of the field difference, with the correct signs **if** this routine implements D and `new` contains the full density. A wave sphere of radius √K can produce differences out to 2√K. Check `rho_cut`, no aliasing, all spin factors, signs and discarded modes before calling the result an upper allowance. Those checks cannot be made from these files.
* 230–254 gets the shift, strict count, two lower penalties, their minimum and the spin factors right for the supplied levels. The last-computed-band guard at 245 is sufficient for the finite ordered spectrum, with a conservative rejection at equality. The untested infinite modes are a separate issue. `main` takes the **last saved** cells entry's ν for frames and Fermi runs. It is the finest only if the input order makes it so. `save` rounds floats to ten significant digits, relevant at ties.

### Mesh, quadrature and the split table

* 177–207 searches unimodular bases, checks the obtuse property, constructs all six paths and uses the correct edge sum for the mean. The maximum uses the missing `general.chord`. **The moment is sampled**, via `cell_points(B,40)`. I recomputed the 40³ rational norms. In units of b² they are **7599/51200** instead of 19/128 for Si and **2401/25600** instead of 3/32 for Na. To reproduce, take (i,j,k) odd from −39 to 39. Form (−i+j+k,i−j+k,i+j−k) for Si or (j+k,i+k,i+j) for Na, divide by 160, and reduce to the nearest lattice point. For sorted absolute coordinates x ≥ y ≥ z subtract from the original square the positive part of max(2x−1, x+y+z−3/4) for Si or of x+y−1/2 for Na. Average. The conventional primitive bases and the 27 candidate shifts suffice here. Equivalently each reciprocal fractional coordinate of a nearest remainder is bounded in absolute value by 1 from the Voronoi planes, with initial fractions in (−1/2,1/2).
* At my sampled curvature this changes the Si upper coefficient from **3.600113 to 3.600587**, the Na coefficient from **0.381371 to 0.381213**. Thus add ≈0.000474/L² to Si, subtract ≈0.000159/L² from Na for this correction alone. At L = 4 the correct sampled losses are 0.225037 and 0.023826 (table 0.22501 and 0.02384). Use the exact moments and proved curvature choices instead. The README warns that the current default sampling of C₂ (reach 5.5/r_min, 6 directions, 3 random k plus the special ones) is coarser than that used for the saved data. `general.second` is absent.
* 266–299 builds barycentric integer coordinates and uses the vertex incidence weights of the subdivisions, correct if `general.cells` returns the intended equal-volume simplices. It averages six shapes, with factor 2 and the indicated sign. The “Fermi” condition is a change of strict **count** at sampled points. An unsampled pocket, a tangency or compensating crossings can be missed. No last-band check analogous to 245 occurs here. The grid ν for these rows can differ from the separately optimised ν in `cells`. The label in the top docstring calling this the loss of Theorem 1 is inaccurate.
* L293's equal sharing of ⟨S⟩ is exact in aggregate by translation. On a single tetrahedron the correct coefficient is \(\langle t_i S\rangle=(\sum_{a<b}d_{ab}^2+\sum_{b\ne i}d_{ib}^2)/120\), by cubic barycentric moments. Equal shares actually hold for the dual-bcc tetrahedra and regular dual-fcc ones. In the elongated dual-fcc tetrahedra the endpoints of the long edge receive 5.5/120 each and the other vertices 5/120 each in units b², instead of 5.25/120. Thus in the flagged Na subset equal sharing may differ by up to 1/21 of the assigned nonnegative charge. The aggregate is unaffected. No split here is an enclosure of a moving-basis integral.

### Windows, separation and formatting

* 79–97 computes the projected residual and symmetrises the compression. For real columns the Cholesky solve gives X = chol(β−M)⁻¹Rᵀ, so λ_max(XXᵀ) equals the norm in Lemma 4. If M fails the step or the resulting bound is nonpositive, the code computes the finite orthogonal complement by full QR. If that also fails positivity it returns infinite loss. This is a legitimate finite fallback. It also means `separation.py` can silently skip precisely a point where Lemma 4 failed but the fallback was good, or report the fallback as “c0 Lemma 4”. Return the raw bound and a status separately. The comparison with the full finite complement, and the output weight size/(sum of sizes · 64), are otherwise appropriate. Replacing one loss changes the total by that weight times the difference, not by the unweighted difference.
* 304–318 chooses the largest **rounded** step among the first 12 eligible m found in a finite scan starting at max(1,count), requiring e[m] > ν+0.3. It does not search all steps. It assumes enough eigenvalues, a nonempty list and a nonzero boundary gap for differentiation. The Cartesian transformation solves Bᵀd = step·e_a, and the derivative sums over all omitted eigenvectors of the **centre basis**, with the right sign. The kinetic derivative is exact. The projector term uses a central difference of step 10⁻³, so an O(h·10⁻⁶) frame error with model-dependent constant is possible. A fixed derivative error need not preserve asymptotic fourth order. Use analytic derivatives or control this error at O(h) for the derivative itself. An exact degeneracy across the chosen cut needs regrouping, not division.
* 321–373 freezes the waves at the centre, shifts H including the nonlocal term and orthonormalises the Taylor columns by reduced QR. The subpoints are equally weighted folded midpoints, with orbit-size weights across centres. One may define the cubature on other cells by **rotating** the representative's rule. Equivalence to using the same unrotated finite point set everywhere is not automatic. There can be face ties and the fractional midpoint shift need not respect all point symmetries. The reference uses the first m+2 eigenvalues, `separation.py` m+1. Check the last is ≥ ν. A successful positive complement in exact arithmetic already implies at most m negative levels, but the code itself has no independent guard for this reference in failed cases. Neither fixed-basis sampling nor the q = 4 against q = 6 comparison controls continuum quadrature.
* A uses the centre's filled columns, B the same on flagged cells and first-order **count** columns elsewhere, C first-order count columns everywhere. A flag requires a different sampled number from the centre or among offsets. D up uses a constant **m-window** with locally optimal occupations on flagged cells but the B/C count frame off them. D low uses the constant m-window on flagged cells and a **linear m-window** elsewhere. These are different off-surface approximations. E uses the linear m-window throughout. The reported minimum c₀ tracks only the linear window, not every D calculation. The formulas 2(exact−a), 2(b−exact), and 2(Tr M−ν·count+exact) are correct for the intended **grand-energy discrepancies**. They do not impose global charge, nor include ½D of the trial density error. The printed exponents are consistent to the accuracy of the rounded rows, not an asymptotic verification.
* `tables.py` formats the two principal tables, using the minimum for “below”, subtraction for width, JSON insertion order for A–E, and both default and explicitly suffixed frame files. Duplicate q = 4 runs can give duplicate rows. Missing files are silently skipped. It does not generate all derived tables or exponents. Despite the command descriptions, the supplied scripts alone cannot reproduce the stored calculations.

## What I did not check

* I did not rerun the authors' SCF, grid-energy, Fermi or frame calculations. The referenced shared plane-wave and gap-route modules, saved constants, densities, tests and JSON results are not among the supplied files. I cannot certify their unit conversions, Fourier indexing, alias control, site signs, actual degeneracies, orbit ordering, density tails, numerical separation point or absolute energies. I checked the supplied source, the indicated arithmetic and independently computed mesh, orbit and curvature results.
* I did not establish the exact global maxima of C₂, a diamond certificate, optimal constants for the two materials, or timings. My curvature bounds are for the listed mathematical inputs. No external pseudopotential source or literature was consulted.
* I checked the cited arguments used here, not the unrelated results of the earlier notes or any external implementation. I have no proof of Fermi-surface geometry for the numerical examples. I did not prove a self-consistent gap, existence of a minimiser, or any thermodynamic-limit claim. None is needed for Theorems 1 and 2.
