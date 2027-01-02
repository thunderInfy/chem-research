| Claim in `lda-lower-bound.md` | Verdict | Reason or repair |
|---|---|---|
| §1, traces and bounded bands | HOLDS AFTER REPAIR | Read bounded \(V\) as a measurable, uniformly bounded family. Fibrewise boundedness alone fails. Use (S) for the band argument. |
| Lemma 1 and the common shift | HOLDS | The off-diagonal trace vanishes by reduction. Only the integrated particle numbers cancel. |
| Lemma 2 | HOLDS AFTER REPAIR | State the undivided inequalities on the whole cell. On \(\{\rho=0\}\) the ratios are undefined and \(\rho_\gamma=\rho_B\). |
| Lemma 3, both branches and sharpness | HOLDS | A constrained quadratic gives the downward branch. All three coefficients are individually necessary, even in two dimensions. |
| §3, imported numerical kinetic inequality | NOT DECIDED | The normalizations and transfer to the cell check out conditional on the whole-space input. I did not verify the factor 1.456. |
| §3, \(w,U_\theta\) and vacuum | HOLDS | The supremum has the stated bounds and the vacuum value is the exact limiting price. |
| Theorem 1, including supercells and collinear spin | HOLDS | Conditional on the stated kinetic bound. Folding preserves the forms, and the spin scalings cancel with one common shift. |
| Corollary, energy bound for any \(\nu\) | HOLDS | Retain (S) at some threshold or at least reduction, use any real constant shift and \(0<\theta<1\). No positivity test is required. |
| Corollary, finite rank | HOLDS AFTER REPAIR | Say “in each fibre, uniformly under the boundedness assumptions”. A nonzero negative band over a positive measure set gives infinite rank on the direct integral. |
| Theorem 2, including \(L\), strictness and neighbourhood | HOLDS | All factors check. Read \(\rho>0\) pointwise for the continuous density, or require finite \(M\). Almost-everywhere positivity alone can give \(M=\infty\). |
| §4, supercell scaling of \(M\) | FALSE | A constant occupied plane wave gives \(M_{\rm super}=M=1\) at every size. The number of holes per supercell grows at fixed holes per primitive cell. |
| §5, “quadratic in \(a\)” | HOLDS AFTER REPAIR | True for \(b=0\) or for the excess over fixed \(ub\) with \(u>8/9\). At \(u=8/9\) an excess of order \(a^{3/2}\) occurs. |
| Theorem 3, both bounds | HOLDS AFTER REPAIR | Specify the weighted price in vacuum, measurable admissible prices, and infimal filling, especially for \(\theta=1\). The lower bound then follows for each \(n\). |
| §5, frozen prices on an interval | HOLDS | Freeze all prices at the right end and test the left end, using the right limit of the **quotient** at zero. |
| §5, “finitely many \(n\) are enough” as a guarantee | FALSE | The two distinguished plane waves below give \(G(n)>0\) for every \(n>0\) but no first interval passes, even after optimizing the prices. |
| §5, exact supercell \(\bar a=\min(1,L^3Mn)\) | FALSE | This is an upper bound. A half-zone rank-two band gives a strict inequality. The large-cell gap interpretation needs a limit in \(n\) too. |
| §5, restriction to one period and closed shells | HOLDS | Separate spin hole and particle counts can differ. An explicit finite model loses minimality under each enlargement. |
| Theorem 4 | HOLDS | The off-diagonal term has factor 4. Two margins of \(\tau/2\) give precisely \(2/\tau\) in the residual bound. |
| §8, residual version of Theorem 3 | HOLDS AFTER REPAIR | Specify \(G(n)\ge\tau n\), counting both holes and particles. A single \(\tau/2\) per pair is insufficient. |
| §8, loss of \(\lVert W\rVert_\infty\) in (2) | HOLDS AFTER REPAIR | Keep the true penalty potentials or their fixed majorants. Replacing the penalties computed at \(s\) also costs their change. |
| §8, change in mean residual | HOLDS | Use the root mean square over \(k\). The factor \(1/2\) under the root is required. |
| §9, (5) from the global curvature bound | HOLDS | Convexity of \(f+C t^{4/3}\) proves it for positive base density, including target zero by continuity. A curvature test at the base alone fails. |
| §9, “every theorem” from (5) | HOLDS AFTER REPAIR | Require defined supporting slopes in vacuum, admissible operators and prices, and a specified compatible spin functional. Change \(W\) for the true derivative. |
| §9, gradient remark | HOLDS | The density argument alone gives no pointwise gradient bound. Singular coefficients depend on the particular functional. |

## Main findings and counterexamples, proved analytically

The strongest problem is the claimed reduction to finitely many tests in §5. It affects how one can establish the hypotheses. I found no violation of the four energy bounds under their meaningful hypotheses. Throughout, \(\langle\cdot\rangle\) denotes the normalized zone integral, \(d=c\rho^{1/3}\), \(l=8/9\), and statements about measurable fields identify changes on null sets. I use the kinetic input as a hypothesis in Theorems 1, 3, 4 and the corollary. The last section specifies it and gives a weaker independent fallback.

### A periodic counterexample to guaranteed finite certification (§5, line 140)

Here is the valid interval argument. Fix \(\theta,u\) **and the occupied price** \(v(u,\bar a(\cdot;n_2))\). Write \(\widetilde G(m)\) for the difference of the two filling energies with these frozen operators and mass \(m\). Mixing admissible contractions proves convexity for the infimum and concavity for the supremum. Hence \(\widetilde G(0)=0\) and \(\widetilde G(m)/m\) is nondecreasing. For \(m\le n_2\) the true occupied price for the same \(\theta,u\) is no larger. Thus a nonnegative test at \(n_1>0\) covers \([n_1,n_2]\). On the first interval test
\[
 \lim_{m\downarrow0}\widetilde G(m)/m
 =\operatorname{ess\,inf}\mathrm{spec}(H_B)
  -\operatorname{ess\,sup}\mathrm{spec}(H_A),
\]
where \(H_B,H_A\) are the two frozen compressions, and the edges are taken over the zone. Testing \(\widetilde G(0)=0\) says nothing. Convexity need not persist when the occupied price varies.

Two scalar bounds will be useful. For every \(u\ge l\) and \(0<z\le1\),
\[
 \frac{(1-z)^{4/3}-1+4z/3}{z}\ \le v(u,z)\ \le\frac43\sqrt z .
 \tag{6}
\]
The lower bound takes \(a=z,b=0\) and is strictly positive. For the upper bound first take \(s=|\sqrt{1-a}-t|\), \(t=\sqrt b\). This maximizes \(h\) at fixed feasible \(a,t\) in the one-sided definition of \(v\), since \(h\) decreases up to 1. Put \(y=1-s,\ e=1-\sqrt{1-a}\le a\). At this endpoint the reverse triangle inequality gives \(t\ge |y-e|\). On \((0,1]\), \(h'''\ge80/27\), so
\[
 h(s)-ut^2\le l y^2-\frac{40}{81}y^3-l(y-e)^2
 \le \frac{16}{9}ay-\frac{40}{81}y^3
 \le \frac{32}{27}\sqrt{\frac65}\,a^{3/2}.
\]
The last coefficient is less than \(4/3\). These estimates also give a continuous zero-price convention at \(z=0\).

Take a unit cubic cell, \(N=1\), \(P_k=|0\rangle\langle0|\) in the plane-wave basis. Thus \(\rho=2,\ d=c2^{1/3},\ \bar a=n\). Write \(U(\theta)\) for the spatially constant \(U_\theta\). Distinguish \(q=(2\pi,0,0)\), with \(T_q(k)=|q+k|^2/2\), minimum \(t_0=\pi^2/2\) at the left face centre of the zone. Let \(x=(k_1+\pi)/(2\pi)\), uniform on \([0,1]\). Choose \(\theta_*\) minimizing
\[
 \theta t_0+U(\theta),\qquad 0<\theta\le1.
\]
It exists by continuity and divergence at zero, shown below. Prescribe the diagonal self-consistent operator by
\[
 H_0(k)=0,\qquad H_q(k)=\theta_*T_q(k)+U(\theta_*)+3d\sqrt x,
 \qquad H_G(k)=T_G(k)+C\quad(G\ne0,q)
\]
with \(C>U(\theta_*)+3d\). Subtract \(T\) and the reference Hartree and exchange potentials to obtain \(V\). It is a bounded constant plus two uniformly bounded, measurable separable corrections. There is a strictly positive common gap above 0, so (S) holds.

At \(\theta_*, u=w(\sigma_*)\) the lowest modified empty band is \(3d\sqrt x\) and the other bands start higher. Hence \(F_B(n)=2dn^{3/2}\), while \(F_A(n)=nd\,v(u,n)\le(4/3)dn^{3/2}\). The theorem's pointwise test passes **strictly for every positive \(n\)**.

Now freeze at any \(n_2>0\). For every permitted \(\theta,u(x_{\rm space})\), even nonconstant, the empty edge is at most
\[
 (\theta_*-\theta)t_0+U(\theta_*)-U(\theta)\le0
\]
by testing the \(q\) plane wave in neighbourhoods of the face centre. The occupied edge is strictly positive by (6), uniformly in the choice of \(u\). Thus every first interval fails. This disproves the unconditional finite-mesh assertion for the proposed test. It does not preclude proving a continuum of inequalities by an analytic estimate, as just done.

A successful finite cover is sufficient. A useful sufficient condition for its existence is a strict limiting edge gap with zero occupied penalty at the origin and strict certificates at every positive mass, with bounded regular prices and finite \(M\). For the first interval use (6) and \(\bar a\le Mn\). Away from zero, the filling energies at fixed prices are continuous in mass and the frozen occupied potential varies continuously under these conditions (one can also use dominated convergence against \(\rho\)). Strict tests then cover small intervals about their test points, and compactness finishes. Nonnegative margins alone give no such assurance.

### What changes with the period or the spin (§§4–5)

Let \(m=L^3\), and let \(n\) count holes **per primitive cell**. A folded primitive orbital has a factor \(m^{-1/2}\) in its supercell normalization. At a supercell quasimomentum \(K_0\), with preimages \(k_j\), the ratio in the definition of the cap becomes
\[
 f_{\rm sc}(K_0,x)=\frac1m\sum_{j=1}^m \frac{2P_{k_j}(x,x)}{\rho(x)}.
\]
Its mean is 1 wherever \(\rho>0\). Thus \(M_{\rm sc}\le M\), and the exact cap is the upper rearrangement integral of \(f_{\rm sc}\) over the fraction \(\min(mn,1)\). It is **bounded by** \(\min(1,mMn)\). A constant rank-one plane wave disproves growth of \(M_{\rm sc}\). For strict inequality in the cap formula, take rank two on half the zone in the first coordinate, occupying two fixed plane waves, and rank zero elsewhere. Then \(M=2\), but even \(L\) gives \(f_{\rm sc}=1\) and cap \(mn\) for \(0<mn<1/2\). Flat occupied and gapped empty levels can be realized by finite-rank adjustments as above.

The local form condition (3) folds unchanged. The neighbourhood from (4) uses \(mn\), and the new \(S_{\rm sc}/\Omega_{\rm sc}\) stays bounded for cubic dilations by the integrable reciprocal-space summand. A radius in holes per supercell can stay of order one while its value per primitive cell shrinks like \(1/m\).

For \(mn\ge1\) the cap equals 1 and \(v(u,1)=1/3\) by \(a=1,b=0\). The best empty price then uses \(u=w\). At a **fixed** positive mass one still tests a difference of integrated fillings. The following is a precise sense in which the large-cell requirement recovers Theorem 1.

* If certificates of Theorem 3 hold for all masses along an unbounded sequence of cell sizes, test one hole per supercell, \(n=1/m\). The cap is 1. Replace any empty price by \(U_\theta\), which only helps. The resulting operators fold from the primitive cell. The per-particle test is now the primitive frozen filling test at \(1/m\). This follows by spectral counting under folding, or by removing off-diagonal fold blocks of trial contractions without changing the two linear energies.
* Extract a subsequence of shares converging to \(\theta_*>0\). Zero is excluded by the uniform divergence of \(U_\theta\) for bounded \(\rho\) and a fixed finite-kinetic empty trial. More explicitly, scale any fixed nonzero admissible primitive empty and occupied trials down separately to mass \(1/m\). The filling inequality implies the empty trial's energy per particle is at least the occupied trial's, for each sufficiently large \(m\). Pass to the limit by dominated convergence of the potentials. Vary the trials to get separation of the essential edges at \(\theta_*\).
* This gives (2) almost everywhere with **some** separating constant \(\nu\). Conversely (2) suffices at every size. Equality with a particular prescribed original Fermi level, or control of exceptional fibres by averaged tests, does not follow. One must use the small masses in the all-mass condition to infer edge separation.

For independent spins let \(n_{A,\sigma}, n_{B,\sigma}\) count holes and particles **without** a factor of two. Only their sums agree. The cap for channel \(\sigma\) uses \(n_{A,\sigma}\), and its empty filling uses \(n_{B,\sigma}\). A possible stronger test uses \(n=\sum_\sigma n_{A,\sigma}/2\), a common cap at \(\min(2n,N)\), and the same prices for both spins. Convexity of the frozen empty filling and concavity of the occupied filling then give twice the single-channel difference at \(n\). Using the original cap at \(n\) is unjustified.

### An exact finite model separating the three classes of competitors

This example concerns the scope of Theorem 3. It is a finite analogue with its kinetic inequality verified. It is not a claim of symmetry breaking for a continuum Coulomb crystal.

Use two sites \(P,Q\) per primitive cell, each of volume \(v_0=2c^3\), and two equally weighted momenta \(+,-\). The occupied orbital is the first site at both momenta, \(N=1\). Thus \(d=1\) there and the other site is vacuum. Take \(D=0\), which removes a nonnegative remainder, and prescribe \(H\) at the reference by choosing \(V=H-T+(4/3)d\) as a matrix, with \(d\) diagonal. Write
\[
 \alpha=K/c^2,\quad b_0=2^{-1/3},\quad \ell=b_0^2,\qquad
 \begin{array}{c|cc}
 &+&-\\ \hline
 T_P&\alpha&\alpha\\
 T_Q&\alpha\ell&5\alpha\ell\\
 H_P&0&0\\
 H_Q&g_+=b_0+1/5&g_-=3b_0+1
 \end{array}
\]
so the reference is a spectral filling. The two momenta are also the symmetric and antisymmetric modes of the two-cell model.

**Kinetic check.** In the site basis the required right-hand side to dominate is \(\alpha\sum_i C_{ii}^{5/3}\) for a contraction \(C\) without spin multiplicity, after dividing the full inequality by two. The \(P\) block works since \(x^{5/3}\le x\) on \([0,1]\). For the folded \(Q\) block it suffices by convexity to check projections. Rank zero and rank two are immediate. For rank one let the cell probabilities be \(p_\pm=(1\pm z)/2\). Its energy divided by \(\alpha\) is at least
\[
 \ell[1+2(1-\sqrt{1-z^2})]\ge\ell(1+z^2)
 \ge \sum p_\pm^{5/3}.
\]
The last sum is at most \((\sum p_\pm^2)^{2/3}=\ell(1+z^2)^{2/3}\) by Jensen. Cross blocks do not affect this argument. Primitive states are a subset. The same check applies to each single spin with the scaled constant.

**Primitive closed-shell certificate.** Take \(\theta=1/(2\alpha b_0)\), \(u=128\) on \(P\) (well above \(w\) by the bound below), and \(U_\theta=b_0/2\) on \(Q\). The two modified empty levels are \(1/5,1\). The cap on \(P\) is \(n\). Define
\[
 J(a)=(1-a)^{4/3}-1+4a/3 .
\]
For \(q=\sqrt{1-a}\), the worst downward \(s\) is \(|q-t|\). Since \(|s-q|\le t,\ |h'(q)|\le(8/3)a,\ h''\le16/9\) on this branch,
\[
 h(s)-ut^2\le J(a)+\frac{16a^2}{9(u-l)},\qquad u>l.
\]
Here \(J(a)\le a^2/3\) by \((1-a)^{1/3}\le1-a/3\). Thus \(v(128,n)\le0.35 n\). The empty filling is \(n/5\) up to \(1/2\) and \(n-2/5\) thereafter. Subtracting \(0.35 n^2\) leaves at least \(0.025 n\) throughout. This certificate passes. Theorem 1 fails since even the best vacuum charge plus the kinetic share on the low mode is \(b_0\), leaving only \(1/5<1/3\) for the occupied charge.

**Spin competitor.** Empty the entire \(P\) band of one spin, keep the other, and fill the low \(Q\) mode of both spins. Total number is fixed. The energy difference per primitive cell is
\[
 g_+-J(1)-2(1/2)^{4/3}=1/5-1/3=-2/15 .
\]
**Two-cell competitor.** In closed shells remove the \(P\) pair on one cell and fill the symmetric \(Q\) orbital across both. The same expression is half the two-cell change, hence again the per-cell change. The strict violations persist under a sufficiently small positive density form with \(V\) readjusted to keep \(H\) fixed. The reference has a genuine kinetic price in this example. Simply dropping that price would be a different test.

The estimate on \(J\) also clarifies the small-hole remark. At fixed \(u>l\) the excess above \(ub\) is \(O(a^2)\). At the endpoint \(u=l,\ t=\sqrt a,\ s=\sqrt{1-a}-\sqrt a\) one gets \(h(s)-lb=(32/81)a^{3/2}+O(a^2)\). Thus the quadratic estimate is not uniform down to \(l\).

### Residual, change of density and the role of reduction (§8, corollary)

All compressed inequalities are on the indicated subspaces. Let \(r^2=\langle\|QHP\|_{\rm HS}^2\rangle\), \(\xi^2=\langle\|X\|_{\rm HS}^2\rangle\). For a finite numerical residual bound one needs \(r<\infty\). The domain assumption by itself is pointwise in \(k\). With an infinite right-hand error the lower estimate is vacuous. The occupied inequality of Theorem 4 controls the kinetic form on \(\operatorname{Ran}P\) and in particular makes \(P\) admissible under the uniform assumptions justified below.

The exact cross term in the first variation is \(4\operatorname{Re}\langle\operatorname{Tr}R^*X\rangle\), from the two adjoint blocks and two spins. Compressing \(\gamma^2\le\gamma\) gives
\[
 X^*X\le A-A^2,\qquad XX^*\le B-B^2.
\]
Hence \(\xi^2\le n\). After the same loss bound as in Theorem 1, the two spare margins \(\tau/2\) contribute \(2\tau n\). Completing the square gives
\[
 \Delta E\ge 2\tau n-4r\xi\ge 2\tau(\xi-r/\tau)^2-2r^2/\tau.
\]
The same reasoning with the two fillings gives \(2G(n)-4r\xi\), so require \(G(n)\ge\tau n\) for all \(n\), using the actual compressions without (S) and the same admissibility requirements. In general \(G(n)\ge\lambda n\) gives error \(2r^2/\lambda\).

For a check against a factor-of-two error, take the single-momentum two-site model of the tests below with \(p=0,\ T=\alpha I,\ H_{QQ}-H_{PP}=g=4/3+50\), off-diagonal \(-r=-0.12\). The vacuum and kinetic prices total 1, and the occupied price is at most \(1/3\), so \(G(n)\ge50n\). For the pure rotation with \(n=(r/g)^2\), half the change is at most
\[
 gn-2r\sqrt{n(1-n)}
 =-(r^2/g)(2\sqrt{1-n}-1)<-r^2/100.
\]
Thus interpreting the remark as just 50 per pair with \(\tau=100\) would be false.

**The corollary cannot silently drop reduction.** In fact one can use a continuum example. Take the uniform plane-wave \(P\) above. Prescribe \(H_{PP}=-C\), \(H_{QQ}=Q(T+C)Q\) with \(C\) large, and a nonzero real negative matrix element \(-r\) between the occupied and one fixed empty plane wave for every \(k\). This is a bounded modification of \(T\) after absorbing the reference potential into \(V\). With \(\nu=0,\theta=1/2\), both negative parts vanish. Rotating the occupied vector by a small positive angle \(\epsilon\) toward that empty wave changes the energy by \(-4r\epsilon+O(\epsilon^2)\), since the reference density is positive and smooth. The conclusion would fail. In the original setting (S) supplies reduction at the original threshold. The shift used to *evaluate* the corollary may then be any single real number.

**Changing \(H\) only.** Write \(s\) for the auxiliary density and
\[
 W=V_H[\rho_P-s]-(4/3)c(\rho_P^{1/3}-s^{1/3}).
\]
With the two penalty potentials held fixed, the changes in the tests are \(QWQ\) and \(-PWP\). Each margin loses at most \(\|W\|_\infty\). If the penalties were computed at \(s\), the changes are actually
\[
 Q[W-(U_\theta[\rho_P]-U_\theta[s])]Q,\qquad
 -P[W+(d[\rho_P]-d[s])/3]P .
\]
A safe extra charge is the sup norm of the positive part of each penalty increase. Using upper bounds on the **true** penalties in the initial test, as suggested at the end of §8, avoids this extra step.

Here is why the distinction matters even for smooth densities of equal mass. On a rectangular torus take \(P\) spanned at every \(k\) by the constant and a reciprocal plane wave \(G\). Then \(\rho_P=r_0=4/\Omega\). Choose the aspect ratio so that \(4\pi/|G|^2=(4/9)c r_0^{-2/3}\) with \(G\) along one axis (fix volume and adjust that length). Put \(s=r_0-\epsilon\cos(G\cdot x)\). The Hartree and exchange changes cancel to first order, so \(\|W\|_\infty=O(\epsilon^2)\). But
\[
 (d[r_0]-d[s])/3=(c/9)r_0^{-2/3}\epsilon\cos(G\cdot x)+O(\epsilon^2).
\]
The compression of the cosine has eigenvalues \(\pm1/2\). Make \(P(H[s]+d[s]/3)P\) scalar by a bounded finite-rank choice of \(V_k\), leaving the empty levels high by a constant shift there. The occupied test at \(s\) then loses order \(\epsilon\), exceeding the claimed \(W\)-only allowance if the penalties also change. This counterexample concerns that reading of the sentence.

**Mean residual.** Minkowski in \(L^2(k;{\rm HS})\) and \(Q\le I\) yield
\[
 r_{\rho_P}\le r_s+\langle\operatorname{Tr}PWQWP\rangle^{1/2}
 \le r_s+\left(\tfrac12\int\rho_P |W|^2\right)^{1/2}.
\]
This is an estimate on the root mean square. The same integrated correction need not bound each fibre separately.

### Correlation and vacuum (§9)

For \(r>0,\ y\ge0\), set \(\phi(t)=t^{4/3}\), \(D_g(y,r)=g(y)-g(r)-g'(r)(y-r)\). Then \(D_\phi(y,r)=r^{4/3}h(\sqrt{y/r})\). Inequality (5) with \(C=c'(x)\) is precisely a supporting-line inequality for \(f+C\phi\) **at \(r\)**. The stated global bound on \(-t^{2/3}f''(t)\) gives
\[
 (f+C\phi)''(t)=f''(t)+(4/9)C t^{-2/3}\ge0\quad(t>0).
\]
With a classical second derivative everywhere on the open interval this implies convexity. Distributional convexity is another sufficient hypothesis. For a fixed \(r>0\) the support inequality extends to \(y=0\) by continuity and \(D_\phi(0,r)=r^{4/3}/3\). In the integral Taylor version, for \(0<y<r\) the comparison integral is \(\int_y^r(t-y)(4/9)t^{-2/3}\,dt\). It has the same finite limit. Even if the remainder formula for \(f\) is not available at the endpoint, the support argument works. A pointwise test on the second derivative **only at the reference** fails. For example \(f(t)=-c\phi(t)-(1-t)_+^4\) at \(r=1\) has the pure exchange curvature but needs a larger constant for every \(y<1\), at least \(c+3\) at zero.

A **reference** zero is different. Use \(D_\phi(y,0)=y^{4/3}\) and require a finite selected slope \(p_0\) with
\[
 f(y)\ge f(0)+p_0 y-Cy^{4/3}\quad(y\ge0).
\]
A finite right derivative works under the global curvature condition. The stated differentiability only for \(t>0\) does not provide one. For example \(f(t)=-c\phi(t)-\sqrt t\) satisfies that curvature bound with \(C=c\) on the open half-line and no finite slope works at zero. Thus the derivative in \(H\) may be undefined there.

For the energy theorems one needs (5) at the actual reference, nonnegative measurable loss coefficients (increase them if necessary), and well-defined energies, slopes, forms and fillings. Bounded coefficients and bounded reference derivative potential are simple sufficient operator assumptions. Use the actual derivative in \(H\) and replace the exchange part of \(W\) by \(f'(\rho_P)-f'(s)\) with the chosen endpoint convention. Use \(C(x)\) also inside \(\sigma,U_\theta\), taking zero loss potentials for \(C=0\), and \(C^2/(4\theta K)\) in vacuum. In Theorem 2 one can majorize by finite \(\sup C\) throughout. For convex remainders one can discard the gain. The exchange identity becomes a lower bound when using (5). Mere continuity and differentiability at positive densities do not guarantee finite energies for every kinetic state, for example for a positive \(t^4\) term. One may allow \(+\infty\) on competitors with the necessary lower control, and use an infimum unless existence is known.

A scalar closed-shell \(f\) does not specify a spin functional. The proof extends, for example, to \(\frac12\sum_\sigma f(2\rho_\sigma)\) by scaling, or to a separately proved spin remainder bound. An arbitrary extension agreeing on closed shells could include a negative multiple of \((\rho_\uparrow-\rho_\downarrow)^2\) with zero first variation there. It could defeat any fixed gap for a polarized trial. No scalar test (5) excludes it. For a functional of the total density only, one can instead use the averaged contraction \((\gamma_\uparrow+\gamma_\downarrow)/2\) when the external operator is spin independent. The extension to gradients fails at the step where one would need orbital values at a point to control derivatives there. A singular gradient coefficient is functional-dependent.

## Proof checks for the basic identities and the four bounds

### Setting, finiteness and existence

I take \(V\) to be a bounded decomposable operator, so \(\operatorname{ess\,sup}_k\|V_k\|<\infty\). If §1 only means each \(V_k\) is bounded separately, “all terms ... finite for every state” is false. Add a positive coefficient \(1/|k_1|\) on one empty plane wave to a uniformly gapped constant-density example, defining a finite value on the exceptional plane. The occupied filling is unchanged, but a trial occupying that wave throughout has infinite external energy and finite kinetic energy. Uniform control, or suitable substitute form and integrability hypotheses, is needed.

Here are details supporting the usual bounded interpretation in three dimensions.

* Initially \(\rho\in L^1\) by the trace. The periodic Coulomb kernel without its constant mode is in \(L^2\) (square summability of the nonzero Fourier coefficients), whence \(V_H[\rho]\in L^2\), and \(\rho^{1/3}\in L^3\). These potentials have arbitrarily small relative kinetic form bound by Hölder, interpolation and the cell Sobolev inequality. The constants are uniform for bounded \(k\), since \(\nabla\) and \(\nabla+ik\) differ by a bounded term. In particular \(H_k\ge T_k/2-C\).
* Under (S) the uniform upper bound on \(H\) in \(P\) gives a uniform bound on the compressed kinetic form. The same is true under the occupied test of Theorem 4. Comparison with free levels gives a uniform rank bound. Normalized occupied vectors have uniformly bounded \(H^1\) norm. Their squared moduli give \(\rho\in L^3\), hence bounded Hartree potential. The exchange potential times such a vector is in \(L^2\). For (S) the eigenvalue equation gives uniform \(H^2\) bounds, and the cell embedding gives bounded, equicontinuous orbitals. Thus \(\rho\) has a continuous bounded representative. In Theorem 4, finite \(r^2\) gives the corresponding **integrated** squared \(H^2\) bound using \(HP=PHP+R\), sufficient for bounded density.
* \(0\le P\gamma P\le P\) controls its kinetic trace. The squared Hilbert–Schmidt triangle inequality applied to \(T^{1/2}Q\sqrt\gamma\) then controls \(B\) by twice the sum of the kinetic traces of \(\gamma\) and \(P\). The square-root density estimate proved below gives \(\rho_\gamma\in L^3\), ensuring finite exchange and Hartree terms. Products with unbounded \(H\) in the traces are understood as forms.

Use of “min” for the original functional at fixed period can be justified directly. The same square-root estimate gives \(\int\rho_\gamma^{4/3}\le C_N(1+T_\gamma)^{1/2}\) by interpolation between \(L^1\) and \(L^3\), where \(T_\gamma=2\langle\operatorname{Tr}T\gamma\rangle\). A minimizing sequence therefore has bounded kinetic energy. Take a weak-star subsequence of the contractions against integrable trace-class fields (equivalently extract finite matrix elements). Positivity and the upper bound pass to the limit, and the kinetic energy is lower semicontinuous by plane-wave truncation. The mass outside a common cutoff of radius \(R\) is \(O(R^{-2})\) uniformly, and off-diagonal trace-norm tails are \(O(R^{-1})\) in mean by factorization through the square root. Thus the trace constraint and pairings with bounded decomposable operators, including \(V\) and bounded density tests, converge. The square roots of densities are bounded in cell \(H^1\), hence compact in \(L^p,\ p<6\). The strong density limit is identified by those bounded tests and gives continuity of both nonlinear terms, for instance by strong \(L^2\) density convergence. This proves attainment. For a union of periods the general lower-bound statements may use infima. Theorem 1 itself exhibits an attaining state.

### Independent derivation of Lemmas 1–3

**Lemma 1.** The diagonal blocks of \(\gamma-P\) are \(-A,B\), with \(0\le A\le P,\ 0\le B\le Q\) by contraction. Taking the mean trace gives \(\langle\operatorname{Tr}A\rangle=\langle\operatorname{Tr}B\rangle=n\in[0,N]\). Expanding the quadratic Hartree form gives its linear potential and \(+D(\delta,\delta)/2\). The exchange derivative is \(-(4/3)c\rho^{1/3}\) including zero. Thus for any constant shift \(\mu\),
\[
\begin{split}
 \Delta E={}&2\langle\operatorname{Tr}(H-\mu)B+\operatorname{Tr}(\mu-H)A\rangle
 +4\operatorname{Re}\langle\operatorname{Tr}(QHP)^*X\rangle\\
 &+\tfrac12D(\delta,\delta)-c\int D_\phi(\rho_\gamma,\rho).
\end{split}
\]
The factor two on the potential trace comes from the density convention. Under (S), \(QHP=0\), giving (1). The loss on vacuum is \(c\rho_\gamma^{4/3}\). A shift depending on \(k\) leaves a term \(2\langle\mu_k(\operatorname{Tr}B_k-\operatorname{Tr}A_k)\rangle\) to restore. Moving one occupation between two different \(k\) sets shows why individual fibre gaps alone need not give a global filling.

**Lemma 2 without point evaluation of distributions.** Fix one countable orthonormal basis \((e_j)\) of the cell and set \(z_{kj}=\sqrt{\gamma_k}e_j\). Functional calculus gives measurable columns. The integrals of the sums of squared norms of \(z,Pz,Qz\) are finite, bounded by \(N\) for each family. Use jointly measurable representatives, obtained for instance by approximation in the product \(L^2\) space. For a.e. \(x\) put
\[
 f_x=(\sqrt2(P_k z_{kj})(x))_{k,j},\qquad
 g_x=(\sqrt2(Q_k z_{kj})(x))_{k,j}
 \quad\text{in }L^2(d\bar k;\ell^2_j).
\]
Testing against bounded multiplication operators and summing the columns proves
\[
 \|f_x\|^2=\rho-\rho_A,\quad \|g_x\|^2=\rho_B,\quad
 \|f_x+g_x\|^2=\rho_\gamma .
\]
For instance \(\sum_j|Pz_j\rangle\langle Pz_j|=P\gamma P\) in trace norm a.e. The three identities hold on a common full-measure set by Tonelli and uniqueness of densities. No measurable eigenbasis, fixed rank or evaluation of \(\delta_x\) is necessary. The direct and reverse triangle inequalities give
\[
 \left|\sqrt{\rho-\rho_A}-\sqrt{\rho_B}\right|
 \le\sqrt{\rho_\gamma}\le\sqrt{\rho-\rho_A}+\sqrt{\rho_B}.
\]
Here \(0\le\rho_A\le\rho\). On vacuum \(\rho_A=0,\ \rho_\gamma=\rho_B\). On the complement divide by \(\sqrt\rho\). The printed ratio form alone is undefined on a positive-measure vacuum.

**Lemma 3.** Write \(q=\sqrt{1-a}\). The range also gives \(|q-s|\le t\). Direct differentiation gives \(h(1)=h'(1)=0,\ h''(s)=(40/9)s^{2/3}-8/3\). The minimum is at 1. For \(s\ge1\), monotonicity gives \(h(s)\le h(1+t)\). Subadditivity of the \(2/3\) power gives
\[
 16/9\le h''(1+t)\le16/9+(40/9)t^{2/3}.
\]
Integrate twice to get \(lt^2\le h(1+t)\le lt^2+t^{8/3}\).

For \(0\le s\le1\) the possible violation is bounded by a quadratic on \(0\le q\le1\).
\[
 h(s)-lt^2-a/3
 \le s^{8/3}-(4/3)s^2+q^2/3-l(q-s)^2 .
\]
The right side is a concave quadratic in \(q\), with maximum at \(\min(8s/5,1)\). For \(s\le5/8\) the maximum is \(s^2(s^{2/3}-4/5)\le0\) since \(25/64<64/125\). For \(s\ge5/8\) it is \(h(s)-l(1-s)^2\le0\) by \(h''\le16/9\) to the left of 1. This covers even \(t>q\). The manuscript's separate quadratic in \(t\) gives the same transition and minimum.

**Sharpness, including joint changes.** In the range alone take \(s=1\pm t,\ a=0,\ t\downarrow0\) to force \(l\), \(s=1+t,\ t\to\infty\) to force 1, and \(a=1,t=s=0\) to force \(1/3\). The first endpoint with \(a=0\) and nonzero interference need not be exactly attainable. For a physical limit use two orthonormal vectors \(p,q_1\) with first coordinates \(\sqrt{a/(a+t^2)},t/\sqrt{a+t^2}\). Occupy \(p\) in \(P\), and \(\sqrt{1-a}\,p\pm\sqrt a\,q_1\) in \(\gamma\). At that site the ratios are exactly \(a,b=t^2,\ s=|\sqrt{1-a}\pm t|\). Take \(a=t^4\) as \(t\downarrow0\) for both quadratic bounds, and fixed \(a\in(0,1)\) as \(t\to\infty\) for the leading power. A disjoint full swap realizes the final \(1/3\) endpoint. In each limit the other terms vanish relative to the term being tested, so no simultaneous lowering or compensation by a finite increase of another coefficient works for these pointwise bounds.

### Theorem 1 and the negative parts

For \(\sigma>0\) take the small-\(t\) limit and use Lemma 3, maximizing \(z-\sigma z^2\) over \(z=t^{2/3}\). This gives
\[
 l\le w(\sigma)\le l+1/(4\sigma).
\]
It is finite convex and continuous there. Also \(h(1+t)\ge t^{8/3}-(4/3)t^2\), since \((1+t)^{8/3}\ge1+(8/3)t+t^{8/3}\) by differentiation. Consequently
\[
 \frac{c^2}{4\theta K}-\frac43d\ \le U_\theta\le
 \frac{c^2}{4\theta K}+ld.
\]
This proves the vacuum limit and uniform divergence at \(\theta\downarrow0\) for bounded \(d\). Directly in vacuum the smallest linear charge for a density \(z\) after paying \(\theta K z^{5/3}\) is \(\sup_{y\ge0}(cy-\theta K y^2)=c^2/(4\theta K)\), \(y=z^{1/3}\). Assigning zero there can invalidate a test. For example, in the single-momentum site model below with \(p=0,\ T=\alpha I,\ g=1,\ r=0,\ \theta=1/(2\alpha)\), the kinetic share is \(1/2\). With a zero vacuum price this would leave \(1/2\) for an occupied charge of at most \(1/3\), passing the global tests. The full swap has half-change \(1-4/3=-1/3\). The correct vacuum price is \(1/2\) and prevents this error.

For \(s\ge1\), \(h(s)\le w t^2+\sigma t^{10/3}\). Multiplication by \(c\rho^{4/3}\) gives \(U_\theta\rho_B+\theta K\rho_B^{5/3}\) since \(t^2=\rho_B/\rho\). For \(s\le1\) use \(w\ge l\) and add \(d\rho_A/3\). The resulting common upper bound holds also in vacuum. In (1) the loss is **subtracted**, and \(\theta K\int\rho_B^{5/3}\le2\theta\langle\operatorname{Tr}TB\rangle\). Therefore
\[
 \Delta E\ge 2\langle\operatorname{Tr} M_Q B+
                         \operatorname{Tr} M_P A\rangle,\quad
 M_Q=Q(H-\nu-\theta T-U_\theta)Q,\quad M_P=P(\nu-H-d/3)P .
\]
No kinetic energy of \(A\) or \(X\) has been spent. The Hartree remainder is positive semidefinite by its nonzero Fourier modes. All signs and shares agree, including \(\theta=1\) for the positivity test.

**Folding.** The reference \(P,H,T\) and primitive multiplication operators are unitarily direct sums over the \(m\) preimages at each reduced momentum. The periodic Hartree potential of repeated \(\rho\) is unchanged because only primitive reciprocal modes occur, and the omitted zero mode agrees. Mean traces and the reference energy multiply by \(m\). Positivity on the direct sum controls arbitrary supercell competitors, even with off-diagonal fold blocks. Use the kinetic inequality at that period, then divide by \(m\).

**Spin.** In each channel the reference density is \(\rho/2\), the exchange coefficient \(2^{1/3}c\), and the kinetic constant \(2^{2/3}K\) by substituting twice the single-spin density into the closed-shell bound and dividing by two. Thus \(d,\sigma,U_\theta\), including its vacuum value, are identical. The single-spin trace has multiplicity one. The Hartree field and positive remainder use the **total** density. The common \(\nu\) cancels on summing the channels. This also works after folding. There is no noncollinear conclusion.

**Corollary.** With reduction and the trace constraint, the last trace lower bound holds for any real constant shift. For \(0\le C\le I\), \(\operatorname{Tr}MC\ge-\operatorname{Tr}M_-\) by the spectral decomposition, even when \(C\) and \(M\) do not commute. If \(0<\theta<1\), the \(Q\) compression is bounded below as a form by \((1-\theta)T-C_0\) on its subspace. The embedding of its form domain is compact, and min–max bounds the number of negative eigenvalues by the number of free levels below \(C_0/(1-\theta)\), uniformly in \(k\). \(P\) already has uniformly bounded rank. Thus the zone traces of both negative parts are finite. At \(\theta=1\) a negative constant on infinitely many empty modes is possible. Even for \(\theta<1\), choosing a sufficiently low shift makes the occupied negative part nonzero on a continuum of \(k\) for constant rank one. Restricting its range to disjoint measurable \(k\) subsets gives infinitely many orthogonal vectors. Ordinary full-space finite rank is false.

### Theorem 2, including the Fourier and neighbourhood constants

Assume the finite \(R,M\) of §4. The trace bound on a positive operator on \(P_k\) gives
\[
 \rho_A(x)\le\langle2\operatorname{Tr}(A_k)P_k(x,x)\rangle\le Mn\rho(x).
\]
For \(n>0\) put \(\eta=\sqrt{Mn}\). On the downward branch \(1-s\le1-\sqrt{1-a}+t\le a+t\), so \(h(s)\le l(a+t)^2\). Use \(2at\le\eta b+a^2/\eta\le\eta b+\eta a\) and \(a^2\le\eta^2 a\). On the upward branch \(h(s)\le lb+t^{8/3}\). A common integrated loss bound is
\[
 l\int d\big[(1+\eta)\rho_B+(\eta+\eta^2)\rho_A\big]+c\int\rho_B^{4/3}.
\]

Let \(T_B=2\langle\operatorname{Tr}TB\rangle\), \(u=\sqrt{\rho_B}\). Write \(u\) as the norm of the column field \((\sqrt2\,e^{ik\cdot x}\sqrt{B_k}e_j(x))_{k,j}\), where the last expression means applying the operator to \(e_j\) before evaluation. Differentiating the norm gives the pointwise norm-gradient bound, first for finite smooth fields or the regularized norm \(\sqrt{\|z\|^2+\epsilon^2}\), then by \(H^1\) approximation and lower semicontinuity. The phase brings in \(\nabla+ik\), and the norm is periodic. Thus
\[
 \int u^2=2n,\qquad \int|\nabla u|^2
 \le 2\langle\operatorname{Tr}|-i\nabla+k|^2B\rangle=2T_B.
\]
This is the required Hoffmann–Ostenhof step, valid at zeros and independent of Lieb–Thirring.

Use \(u=\Omega^{-1/2}\sum_G u_G e^{iG\cdot x}\). The inverse Fourier map has \(\ell^1\to L^\infty\) norm at most \(\Omega^{-1/2}\) and \(\ell^2\to L^2\) norm 1. Interpolation at the midpoint gives \(\|u\|_4\le\Omega^{-1/4}\|u_G\|_{4/3}\). For \(w_G=1+|G|^2\), Hölder with exponents \(3/2,3\) gives
\[
 \sum |u_G|^{4/3}
 =\sum(w_G|u_G|^2)^{2/3}w_G^{-2/3}
 \le \left(\sum w_G|u_G|^2\right)^{2/3} S^{1/3}.
\]
Cube this inequality for the fourth power of the sequence norm. The result is \(\int u^4\le(S/\Omega)(2n+2T_B)^2\) with \(S<\infty\) in dimension three, including \(G=0\). A second Hölder application to \((u^2)^{2/3}(u^4)^{1/3}\) gives
\[
 \int\rho_B^{4/3}\le (2n)^{2/3}(S/\Omega)^{1/3}(2n+2T_B)^{2/3}.
\]
Put \(\mathcal E=2\langle\operatorname{Tr}(H-\nu-ld)B\rangle\). By (3), \(\mathcal E\ge2\kappa n\) and \(T_B\le\mathcal E+2\beta n\). Hence \(2n+2T_B\le [2+(1+2\beta)/\kappa]\mathcal E\). Extract one power of \(\mathcal E\) using \(\mathcal E^{-1/3}\le(2\kappa n)^{-1/3}\). This yields exactly
\[
 \int\rho_B^{4/3}\le Ln^{1/3}\mathcal E,\qquad
 L=2^{2/3}(S/\Omega)^{1/3}(2\kappa)^{-1/3}
        [2+(1+2\beta)/\kappa]^{2/3}.
\]

The residual linear losses integrate to at most \(2nlcR(2\eta+\eta^2)\). Since \(1-cLn^{1/3}\ge0\), we may use the lower bound on \(\mathcal E\), obtaining
\[
 \Delta E\ge 2n[\kappa(1-cLn^{1/3})+\kappa_P-lcR(2\eta+\eta^2)] .
\]
The sign condition on that factor of \(\mathcal E\) is essential. The bracket tends to \(\kappa+\kappa_P>0\), so a positive radius exists. Both tests are monotone in the adverse direction with increasing \(n\).

For \(D_{\rm HS}^2=\langle\|\gamma-P\|_{\rm HS}^2\rangle\), Cauchy–Schwarz gives \(n=-\langle\operatorname{Tr}P(\gamma-P)\rangle\le\sqrt N D_{\rm HS}\). Conversely \(\gamma^2\le\gamma\) gives \(D_{\rm HS}^2\le2n\) by expansion. Thus \(n=0\) forces equality a.e. For \(N>0\) the advertised closed ball of radius \(n_0/\sqrt N\) is included, with strict inequality off \(P\). The trivial \(N=0\) class has only the zero state.

**Meaning of positivity.** Pointwise positivity on the compact cell and the continuity proved above give a positive minimum. If “\(\rho>0\)” means only a.e., even (3) need not make \(M\) finite. Here is a construction. Take a smooth periodic function positive away from one point and flat there, for example \(e^{-1/|x|^2}\) near 0. On disjoint zone sets of probabilities \(2^{-j}\), \(j\ge1\), occupy its normalized sum with a nonnegative smooth bump centred at distance \(2^{-j}\) from 0, with disjoint supports of radii \(r_j\) proportional to \(2^{-j}\) and heights \(r_j\). Choose the centres inside a coordinate chart by common rescaling. The \(H^2\) norms are uniformly bounded since the bump's second derivative has \(L^2\) norm \(O(r_j^{1/2})\). Near its centre the \(j\)-th bump dominates even its zone-averaged background, giving ratios of order \(2^j\). The density vanishes only at 0. Set \(H=-C P+Q(T+C)Q\). The \(H^2\) bound makes \(H-T\) uniformly bounded. Subtract the bounded reference potentials to set \(V\). Large \(C\) and a sufficiently large \(\beta\) give (3) with \(\nu=0\). Then the printed \(M\) radius fails. This example targets only the weaker reading of the positivity hypothesis.

### Theorem 3, precise filling argument (§5, lines 130–138)

On \(\rho>0\), set \(f_x(k)=2P_k(x,x)/\rho(x)\) and \(m_k=\min(1,\operatorname{Tr}A_k)\). Then \(0\le m_k\le1,\ \langle m_k\rangle\le\min(n,1)\) and \(A_k\le m_k P_k\). Therefore
\[
 a(x)\le\langle f_x m\rangle\le
 \int_0^{\min(n,1)} f_x^\downarrow(z)\,dz=\bar a(x;n)\le1 .
\]
For the middle step move mass to the largest \(f_x\), taking a fraction at a tie. Equivalently the upper integral is the infimum over \(\lambda\ge0\) of \(\lambda\min(n,1)+\langle(f_x-\lambda)_+\rangle\). Rational thresholds suffice, proving measurability. This works with variable rank and also for weighted atoms with fractional selection.

For \(a>0,\ s\le1\), the maximum at fixed \(a,t\) occurs at the lower endpoint \(|\sqrt{1-a}-t|\) provided it is at most 1. Thus the one-sided range in the definition of \(v\) suffices. Lemma 3 gives the upper bound \(1/3\), and (6) supplies nonnegativity and the limit at zero. At \(a=0\) use \(h(s)\le lb\) directly. The supremum is measurable for measurable \(u,\bar a\), e.g. parameterize \(a=\lambda\bar a,\ t=\mu(1+\sqrt{1-a})\) and use a dense countable set in \(0<\lambda\le1,\ 0\le\mu\le1\). This also proves continuity in a positive cap at fixed finite \(u\), by restricting away from zero and using (6) on the omitted tail.

Use the **weighted** empty price \(Z\ge U_\theta\). On \(\rho>0\) it is \(ud\). In vacuum take at least \(c^2/(4\theta K)\). Put the occupied weighted price \(Y=d\,v(u,\bar a)\) equal to zero there. This avoids both \(0/0\) and \(0\cdot\infty\). Measurable bounded \(Z\) is sufficient. More general prices need well-defined forms and finite fillings for a useful certificate. The manuscript's unrestricted “a function \(u\)” cannot by itself guarantee any spectral filling. For example one could subtract a nonintegrable positive singularity from the empty operator even at constant \(\rho\).

For fixed mass and prices use
\[
 F_B(n)=\inf_{0\le C\le Q,\ \langle\operatorname{Tr} C\rangle=n}
    \langle\operatorname{Tr}(H-\theta T-Z)C\rangle,\qquad
 F_A(n)=\sup_{0\le C\le P,\ \langle\operatorname{Tr} C\rangle=n}
    \langle\operatorname{Tr}(H+Y)C\rangle
\]
over finite kinetic trials. These operators are compressed on their respective ranges. For \(\theta<1\) and bounded prices the empty fibres have compact resolvent. In an eigenbasis the diagonal occupations lie in \([0,1]\), sum to the required mass **after** zone averaging, and alone determine the linear trace. Fill the lowest energies across the zone up to a common cutoff, fractionally at the cutoff. Indeed the integral of \((\lambda-\lambda_F)(c-c_{\rm fill})\) is nonnegative for each lower filling with competing occupations \(c\). The cutoff term cancels on integration. Reverse the ordering for \(A\). Measurable spectral projections and fractional filling handle degeneracies. This uses neither integer \(n\) nor a trace constraint at each \(k\).

At \(\theta=1\) a bounded empty operator can have no lowest eigenstate. For example with constant occupied plane wave, arrange \(Q(H-T-Z)Q=Q(C+\cos(2\pi x_1))Q\) on a unit cell by a bounded local potential and finite-rank adjustments decoupling \(P\), with \(C\) large for (S). The bottom \(C-1\) is approached by orthogonal mean-zero functions concentrated near the minimum, but cannot be attained by any normalized function. The variational infimum handles this case. The edge formula used in the interval proof follows by testing nonzero finite kinetic trials near an essential edge and scaling their mass down. In the bounded case one can approximate by finite kinetic vectors before scaling.

Now \(A,B\) themselves are feasible. Combining the upward price, downward price and kinetic inequality gives \(\Delta E\ge2[F_B(n)-F_A(n)]\). The prices may be selected independently for each \(n\). The unconditional lower bound uses the infimum of this selected function of mass, or one may first take the supremum over legal price choices at each mass. Include \(n=0\) separately to obtain \(E(P)+2\min(0,\inf_{0<n\le N}G(n))\). No existence of a joint optimizer over prices is needed.

## Tested in floating point

I used Python 3 with the standard library. NumPy was unavailable. I used the supplied script for the formulas only. The searches below minimize the energy difference or its ratio to the excited mass, with trial Hamiltonians chosen at or near the certificate thresholds. They are separate from the analytic proofs. No random sampling is used for these results.

For scalar minimizations I included both endpoints and used 4,096 uniform subintervals, then 64 golden-section steps around each sampled local minimum, retaining the sampled points too. The following definitions give the objectives and parameters for reproduction. Unless indicated, the reported objective is \(\Delta E/2\) per primitive cell. The site models have \(D=0\) and \(V\) chosen to realize the specified \(H\) at \(P\). Dropping the positive Hartree remainder in this way tests the least favourable sign. A finite example here tests the algebra subject to its stated inequalities, without assuming the continuum kinetic inequality holds automatically.

### Theorems 1 and 4, and corollary

Use one momentum, two sites of volume \(2c^3\) as above, \(T=\alpha I\), \(\alpha\simeq4.097549638\). For every contraction in the site basis, the kinetic condition follows directly from \(\sum C_{ii}^{5/3}\le\operatorname{Tr}C\). Put \(P\) on \((\sqrt p,\sqrt{1-p})\), with empty vector \((-\sqrt{1-p},\sqrt p)\). In this basis take \(H_{PP}=0,\ H_{PQ}=-r\), and
\[
 \theta=1/(2\alpha),\quad
 a_P=\tfrac13[p^{4/3}+(1-p)^{4/3}],\quad
 b_Q=1+l[(1-p)p^{1/3}+p(1-p)^{1/3}],\qquad
 H_{QQ}=g=a_P+b_Q+\tau-\mathrm{cut}.
\]
Here \(b_Q\) uses the proven upper bound \(ld+1/2\) on \(U_\theta\) and \(\theta T=1/2\). Use \(\nu=a_P+\tau/2\). With cut zero both diagonal tests have the required spare. At \(p=0\) the bound on the tested empty site is exact.

For a contraction of trace one and empty occupation \(n\), its real coherence \(z\) lies in \([-\sqrt{n(1-n)},\sqrt{n(1-n)}]\). The objective is concave in \(z\), so test both endpoints, including complex and mixed competitors by this reduction. For
\[
 x=p(1-n)+(1-p)n-2\sqrt{p(1-p)}z,\qquad
 J_p(x)=D_\phi(x,p)+D_\phi(1-x,1-p),
\]
minimize \(gn-2rz-J_p(x)\) using \(n=\sin^2 t,\ 0\le t\le\pi/2\). I also minimized the quotient over \(10^{-6}\le n\le1\) for Theorem 1. The extreme two-spin rank choices at total trace two are \((1,1),(0,2),(2,0)\), since the functional is concave here and fractional eigenvalues admit trace-preserving transfers. The last two have the same half-change \((g-J_p(0)-J_p(1))/2\).

| \(p\) | Theorem 1 minimum \(\Delta E/(2n)\) on searched range | \(n\) there | polarized half-change | Theorem 4 minimum half-change, \(\tau=0.25\) | same, \(\tau=100\) |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 1.2645673 | 0.000001 | 0.7787397 | −0.00943193 | −0.000142202 |
| 0.08 | 0.8714383 | 0.7056000 | 0.4915409 | −0.00884768 | −0.000142137 |
| 0.0001 | 0.1029784 | 0.9996000 | 0.0516148 | — | — |
| 0 | 0 | 1 | 0 | −0.01032885 | −0.000142121 |

Theorem 1 used \(r=\tau=0\) and gave minimum half-change zero including \(P\). Theorem 4 used \(r=0.12\) with lower bounds \(-0.0576\) and \(-0.000144\) respectively. At \(p=0.5,\tau=100\) the optimizer was near \(n=1.40425\cdot10^{-6}\), close to saturating the residual bound. With \(p=0,\tau=r=0,\mathrm{cut}=1/4\), the failed-certificate corollary gave exactly \(-1/4\) for the half-change, attained at \(n=1\). This is also an exact full-swap check on the signs and vacuum price.

### Theorem 2

I used a two-mode Galerkin example on the unit cube at \(k=0\), with real orthonormal orbitals \(1,\ q=\sqrt2\cos(2\pi x_1)\). The kinetic energies are \(0,2\pi^2\). No positive full-space kinetic bound is assumed at this one momentum. The square-root gradient and Fourier estimates do apply. Take \(H=\operatorname{diag}(0,ld+\kappa+\kappa_P)\), \(d=c2^{1/3}\), \(\kappa=0.5,\ \kappa_P=\nu=0.01,\ \beta=2\pi^2-\kappa,\ M=1\). These give (3) in the trial space. Use
\[
 S\le1+52/(2\pi)^4
\]
by counting \(24j^2+2\) points on each max-norm shell \(j\ge1\) and bounding both \(\sum j^{-2}\) and \(\sum j^{-4}\) by 2. With this conservative \(S\), \(L=30.03356248\). Bisection of the second margin in (4) on \([0,(cL)^{-3}]\), then taking 99 percent of its root, gave \(n_0=8.76751904\cdot10^{-5}\), \(cLn_0^{1/3}=0.98541117\), and remaining bracket \(0.00173215\).

Again coherence endpoints minimize at fixed mass, with identical values by translation. I minimized
\[
 ld+\kappa+\kappa_P-\frac{d}{n}
 \left[\int_{\rm cell}|\sqrt{1-n}+\sqrt n\,q|^{8/3}-1\right]
\]
on \([0,n_0]\), using its right limit at zero. To avoid subtractive cancellation I used the even binomial terms through order 24, \(\int q^{2j}=2^{-j}\binom{2j}{j}\), and `expm1` with `log1p` for the constant term. The minimum ratio was 0.510000 at the zero limit. The value at \(n_0\) was 0.51004734066, agreeing within \(2\cdot10^{-12}\) with direct 4,096-point periodic quadrature. This model approaches the coefficient \(l\) exactly in the quadratic variation. Reducing the actual gap below \(ld\) would reverse the small-angle sign.

### Theorem 3 and enlarged competitor sets

In the two-momentum example above let \(B_0(n)=g_+\min(n,1/2)+g_-\max(n-1/2,0)\). At fixed \(n\) the whole site density is fixed and filling the lower mode first is optimal, since the sites are disjoint and \(H\) is diagonal. The trial is feasible by taking diagonal contractions. Minimizing
\[
 [B_0(n)-J(n)-n^{4/3}]/n,\qquad 10^{-7}\le n\le1,
\]
gave \(0.07296614068\) at \(n=0.5\). The lower estimate for \(G(n)/n\) using \(v\le0.35 n\) reached 0.025 at the same mass. The unrestricted primitive minimum change was zero. Here \(\theta=0.1537407916,\ g_+=0.9937005260,\ g_-=3.3811015780\).

I then minimized over spin transfers. For empty masses \(i,j\) fill their low modes first, and concentrate the holes at \(h=\min(1,i+j)\) and \(i+j-h\) by convexity of \(J\). On each polygon cut out by \(i,j=1/2\) and \(i+j=1\), the resulting objective is concave, so it suffices to enumerate the vertices from \(\{0,1/2,1\}^2\). The minimum total change was \(-0.1333333333\) at \(i=j=1/2,\ h=1\). For one localized hole in the folded cell, I optimized a rank-one empty orbital with high-mode weight \(x\) and phase chosen for the largest imbalance. Its half-change per two-cell system is
\[
 g_+(1-x)+g_-x-p^{4/3}-(1-p)^{4/3}-1/3,\qquad p=1/2+\sqrt{x(1-x)}.
\]
The search found \(-0.1333333333\) at \(x=0\), consistent with the exact counterexamples. No global classification of folded minimizers is needed.

**Theorem 1 at the spin and supercell threshold.** I reran both enlarged searches increasing only \(g_+\) to \(b_0+1/3\). At the same share and \(\nu=1/3\) both signs of (2) now hold, with equality on the occupied and low empty modes. The spin minimum was 0 and the folded rank-one minimum was \(1.1\cdot10^{-16}\) at \(x=0\), analytically zero in both cases.

**Negative control for the imported hypothesis.** In the single-momentum site model set \(p=0,\ T=0,\ g=3/5,\ r=0,\ \nu=13/30,\ \theta=1\). Keep using the claimed positive \(K\) in the prices. The occupied margin is \(1/10\) and the empty margin is \(3/5-13/30-1/(4\alpha)>1/10\). The Theorem 3 prices also pass at every mass since \(v\le1/3\). Yet the full swap gives half-change \(3/5-4/3=-11/15\). This would also defeat the zero-residual bound of Theorem 4. Exactly the kinetic hypothesis fails. This is a diagnostic against applying these global tests blindly to a discretization.

## Imported input, conditional conclusions and unchecked items

**Precise input used.** For every lattice under consideration, including enlarged cells, use normalized Lebesgue measure on the full Brillouin zone, ordinary volume measure in real space and the spinless contraction \(0\le B_k\le I\), measurable with finite mean mass and kinetic trace. For \(b(x)=\langle B_k(x,x)\rangle\) one needs
\[
 \left\langle\operatorname{Tr}\tfrac12|-i\nabla+k|^2 B_k\right\rangle
 \ \ge\ 2^{2/3}K\int_{\rm cell} b^{5/3},
 \qquad K=\frac{3}{10}(3\pi^2)^{2/3}(1.456)^{-2/3}.
\]
Equivalently \(2\langle\operatorname{Tr}T B\rangle\ge K\int(2b)^{5/3}\). No fixed rank, idempotence, lower-order subtraction, or exclusion of the constant Fourier mode is allowed. This is a statement about the density **after** the zone integral. A single periodic fibre at \(k=0\) fails on the constant function. A finite quadrature must have its own justification. Numerically the displayed expression is \(2.23508651406\ldots\). The printed 2.2351 rounds upward and should not be used as a rigorous lower constant.

**Normalization and transfer.** A sufficient whole-space input for one spin and \(-\Delta\) is the kinetic coefficient \(\frac35(6\pi^2)^{2/3}(1.456)^{-2/3}\) for density matrices between 0 and 1. Halve for \(T\) and divide by \(2^{2/3}\) for the closed-shell convention. Equivalently one can start from the order-one negative-eigenvalue bound for \(-\Delta-V\) with coefficient \(1.456\,L_{1,3}^{\rm cl}\) multiplying \(\int V_+^{5/2}\), \(L_{1,3}^{\rm cl}=1/(15\pi^2)\). The variational principle and pointwise optimization of \(bV-LV^{5/2}\) give coefficient \((3/5)(2/(5L))^{2/3}\). This explains the exponent and direction of the factor.

For the sufficient per-cell direction one can localize the periodic direct-integral contraction on all of space. Sandwich it by a real smooth cutoff between 0 and 1, equal to one on a box of \(j^3\) cells, zero beyond a fixed-width boundary layer and with uniformly bounded gradient. The result is a trace-class contraction with density \(\chi_j^2 b\). Expanding \(\nabla(\chi_j\psi)\) on Bloch columns shows that the kinetic term is \(j^3\) times the cell kinetic trace plus \(O(j^2)\) since the layer meets \(O(j^2)\) cells, with cross terms controlled by Cauchy–Schwarz and finite local mass and kinetic energy. The density-power integral is at least the interior \(j^3\int b^{5/3}\). Divide and pass to the limit. The whole-space inequality suffices for this direction without a proof of equality of the optimal constants.

**Independent weaker fallback.** The following proves a usable smaller coefficient without the quoted numerical input. Split each column of \(\sqrt B\) into modes with \(T\le E\) and \(T>E\), using the full-zone column norm of Lemma 2 with multiplicity two. The low part has squared norm bounded by the free projector density because \(B\le I\). Unfolding the zone gives this density exactly as
\[
 \frac{2}{(2\pi)^3}\,\frac{4\pi}{3}(2E)^{3/2}=C_0 E^{3/2},
 \qquad C_0=\frac{2^{3/2}}{3\pi^2}.
\]
The high part therefore has squared norm at least \((\sqrt{\rho_B}-\sqrt{C_0}E^{3/4})_+^2\). Integrating in \(E\) and space gives the kinetic trace on the left by the spectral layer integral. Since \(\int_0^1(1-z^{3/4})^2\,dz=9/35\), this proves the inequality with
\[
 K_{\rm weak}=(9/35)C_0^{-2/3}=\frac37\,\frac3{10}(3\pi^2)^{2/3}.
\]
It does not establish the larger numerical value in the manuscript.

**If the input worsens.** For a smaller valid \(K_*\), using the old charge leaves an uncontrolled loss up to \(\theta(K-K_*)\int\rho_B^{5/3}\) in that proof. Recompute \(\sigma,w,U_\theta\) and the admissible \(u\)'s. At fixed \(\theta\) the empty price increases weakly as \(K\) decreases, exactly in inverse proportion in vacuum. The set of permitted prices shrinks, so the best available filling test cannot improve. Theorem 1, the corollary, Theorem 3 and both residual arguments must be retested. The algebraic form of their implications survives with any valid positive constant. Theorem 2 and the three lemmas are independent of it. A weaker published estimate by itself would not prove the original energy conclusion false.

**What remains unverified.** I used only the supplied text and formulas. I have not checked the cited papers, their constants, publication or novelty claims, other programs or quadratures, §§6–7, the correlation tables or fits, or any material-specific hypothesis. I have no independent basis here for declaring the imported factor correct or incorrect. The floating-point searches are diagnostic and do not certify continua, and the finite symmetry examples do not establish symmetry breaking in a real material. All positive conclusions above are derived under the stated assumptions or labelled as numerical tests. I relied on no additional physical conjecture.

