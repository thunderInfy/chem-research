| Claim | Verdict | Finding or repair |
|---|---|---|
| Theorem 2, every minimiser at **every** k | HOLDS AFTER REPAIR | Identify states modulo zone-null sets. The gap holds at every k. Every minimiser agrees a.e. with the spectral representative defined at every k. A half-filled modification at one k refutes the literal pointwise claim. |
| Theorem 3, uniqueness | HOLDS AFTER REPAIR | Unique modulo null sets, or unique with the spectral representative. Carry forward H1–H3 and Theorem 2 including (4). All printed form constants suffice. |
| §5, freezing diagonal weights leaves polynomial integrands and exact quadrature | FALSE | Even a linear frame gives a rational integrand. Even a constant projector allows measurable nonpolynomial residuals. Certify polynomial surrogates and their errors, or supply independent integration bounds. |
| §5, exact coefficients of the true density from the polynomial frame | HOLDS AFTER REPAIR | Finite Fourier support in space holds. Exact polynomial quadrature gives the surrogate density. For the true density assume separate coefficient data or propagate enclosures. |
| Theorem 1, (3), existence and items 1–4 | HOLDS | Use the weak-* measurable operator space for the dual. No gap, commutation or fibrewise charge constraint is needed. |
| Theorem 2, size estimates, gap and common separator | HOLDS | Use the cube-root comparison with positive reference, and the spectral projector as competitor. The separator is common, usually nonunique. |
| Theorem 3, two-projector comparison | HOLDS | The argument works even on the zero set of the new reference density. The kinetic estimate gives a slightly better constant than required. |
| Lemma 1, diagonal inverse bound, frame identities, both scalar p inequalities and the three stated error bounds | HOLDS | In the stated operator setting, with full column rank for the frame and with the true density in the errors. Lemma 1 is sharp. |
| Unqualified use of \(1/p^2\) as an upper bound in LB weights | FALSE | Take \(\rho=1,\ p=1+\epsilon\). Enforce \(p^3\le\rho\) or include a correction. As an approximation it is fine. |
| Locality, spin and other solutions remarks | HOLDS | These are scope statements. Even all three tests do not certify a global minimum. Uniqueness can be extended to some other low-energy Aufbau solutions as explained below. |
| Supercell scaling of (2) | HOLDS AFTER REPAIR | For exact folding, fixed margins, and a **nonzero** fixed primitive residual, the trap eventually fails. The admissible scale of \(n_0\) stays of order one in supercell units. Small residual alone does not create the margins. |
| “A statement uniform in 𝓛 is open” | NOT DECIDED | No precise statement or literature check. Two natural readings can be settled here. A uniform radius per primitive cell is false in general, while a uniform local result in supercell units around the folded solution follows under Theorem 3. |
| Fixed nonnegative core, exchange Taylor losses | HOLDS | Use the true shifted derivative in H and keep valence densities in the loss majorants. The potential-difference bounds also survive by a separate argument. Reusing the old operator tests or absolute energy is false. |
| Reported mesh margins, original random percentages and linked implementations | NOT DECIDED | Programs and input data were unavailable. Independent tests are below. |

## Proved findings

I use \(\langle\!\langle\cdot\rangle\!\rangle\) for the normalized zone integral, ordinary spatial integrals on the cell, and \(\lambda=8c/9,\ \mu=4c/3\). Norms of matrices without HS are operator norms. Put \(r=\rho^{1/3}\) **only in the derivations below**, writing \(r_{\rm res}\) for the certificate's unweighted residual. All energy traces with a potentially unbounded operator are form traces.

### 1. A pointwise failure that survives every test

Use the unit cube, \(N=1\), the constant wave as P and the centered cubic zone. Prescribe H diagonal with level 0 on P and \(T_k\) on every other wave. The resulting V is the bounded scalar exchange compensation plus a bounded correction on P. Here \(\rho=2\), the Hartree potential vanishes and the other levels are at least \(\pi^2/2\). Take \(\nu=1/4,\ \kappa_P=1/4,\ \kappa=1/2\) and sufficiently large finite \(\beta,j\). The residual vanishes. Choose \(n_0\) sufficiently small. All tests through Theorem 3 pass, with \(n_1=w=w_P=w'=\theta=0\). By (3), P minimises in the ball.

Change P at just one k to half the sum of P and a different one-wave projector. This even preserves trace one there, but it is not idempotent. No integral, density, energy, distance or first variation changes. It is another minimiser as a pointwise family. This is the only kind of ambiguity I found for uniqueness. It disappears in the usual direct-integral convention. Pointwise spectral separation still uses the **every-k** hypotheses on the supplied representatives of P and V.

### 2. The gap between §5 estimates and finite verification

Freezing \(|G+k|\) at its infimum only replaces diagonal denominators by constants. For a concrete example let \(t\) be a linear coordinate of k running symmetrically over \([-a,a]\), \(0<a\ll1\). In two waves take \(U=(1,t)^T\), \(P=UU^*/(1+t^2)\) and diagonal H with level difference \(d\ne0\). The density is constant by oddness of the interference term. At the allowed weight \(s=0\) the weighted upper-bound integrand including \(\kappa\) is
\[
 \|QHP\|_{HS}^2=d^2t^2/(1+t^2)^2.
\]
It is not polynomial. One can use the preceding cube model with the second level set to a fixed high value on the selected wave. The bounds in (1) persist for small a if one reduces the occupied margin, for example to \(1/8\), and the residual tends to zero. On a coordinate interval \([0,a]\) instead, the averaged off-diagonal entry of P itself is \(\log(1+a^2)/(2a)\). Trigonometric polynomial in **space** does not imply polynomial in **k**.

More basically, with constant P an off-diagonal entry of V can be a small multiple of the indicator of the complement of any finite set of sample points. Its residual is invisible there. A finite check for general measurable data cannot follow from a mesh alone. A sufficient repair for a particular application is to bound all nonpolynomial terms, tails and projector errors rigorously and integrate an explicitly polynomial upper estimate with a rule of adequate degree. The missing programs might do this. The text alone does not show it.

**What does follow in §5.**

* For Lemma 1 work on the form domain in Q. The P block of \(J-t\) is negative definite. Adding \((t-PJP)^{-1}PJ\phi\) to \(\phi\in Q\) makes the result form-orthogonal to P for \(J-t\). Its form must be nonnegative by the negative index bound. Thus
\[
 QJQ-t\ \ge -QJP(t-PJP)^{-1}PJQ\ \ge -\|QJP\|^2/(t+h).
\]
The matrix with diagonal \((-h,t-|z|^2/(t+h))\) and off-diagonal z has upper eigenvalue t and attains equality. H1 supplies the domain and bounded off-diagonal block needed here.
* Convex combination on Q gives \(K\ge QD_sQ\), where the constant part of \(D_s\) is \(\kappa-s(\kappa+\beta)>0\). For a vector in Q the inverse quadratic form is the supremum of \(2\Re\langle u,v\rangle-\langle v,D_sv\rangle\) over v in Q. Enlarging to the whole form domain proves the second inverse inequality in the stated direction. Consequently \(\omega^2\le\kappa\langle\!\langle\operatorname{Tr}Z^*D_s^{-1}Z\rangle\!\rangle\). Replacing \(|G+k|^2/2\) by its infimum can only increase this bound.
* Write \(Y=US^{-1/2}\). Then \(Y^*Y=I\) and \(P-U(1-F)U^*=YF^2Y^*\) lies between 0 and \(\epsilon^2P\). Taking densities and traces gives exactly the printed pointwise bounds and integrated error \(2\langle\!\langle\|F\|_{HS}^2\rangle\!\rangle\). No smallness is needed for the identities. For useful relative inversion take \(\epsilon<1\), so \(\tilde\rho\le\rho\le\tilde\rho/(1-\epsilon^2)\). Each unnormalized Fourier integral of the difference is bounded by its mass. The second-order statement concerns this surrogate error, not arbitrary uses of U as an orthonormal frame. Uniform control of nonlinear operations can require a positive lower bound.
* For \(p>0\), factor the difference of cubes to obtain \(|p-r|\le |d|/p^2\). The normalized tangent error at \(\tau=\rho/p^3\) divided by \((\tau-1)^2\) is
\[
 \frac49\int_0^1(1-t)[1+t(\tau-1)]^{-2/3}\,dt .
\]
It decreases from \(1/3\), with continuous value \(2/9\) at 1. Multiplying back gives the upper bound \(d^2/(3p^2)\) and nonnegativity, including vacuum. The energy using the tangent overestimates the true energy by at most \(c\int d^2/(3p^2)\). For the same fixed P, dropping Q in the HS error and using the spin convention gives
\[
 |\Delta r_{\rm res}|\le \mu(\tfrac12\int\rho d^2/p^4)^{1/2}.
\]
The shifts of H and J cost at most \(\mu\) and \(\mu+\lambda=20c/9\) times \(\|d\|_\infty/p_{\min}^2\), respectively. This covers all three inequalities of (1), with corresponding changes of margins. It is not an estimate for changing P too. The weighted norm also depends on K.
* If only \(p^3-\tilde\rho\) is known, add the density error before using these bounds. For LB (7b), if \(|d|/p^3\le q<1\), an upper bound is \((1-q)^{-2/3}/p^2\). When changing a test potential check both (7a) and (7b). Theorems 1–3 need no such weight. “Only the first has to be sharp” is practical advice at most. Coarse bounds can lose a gap, the trap, the desired interval width or uniqueness.

### 3. Independent derivation of Theorem 1

**What can be imported.** LB Lemma 1 as printed uses a zero off-diagonal block. Expand the linear part directly instead. Writing \(\mathcal A\) for zone averaging and \(\mathcal L\) for the nonnegative exchange tangent loss gives
\[
 \Delta E=2\mathcal A\operatorname{Tr}[(H-\nu)B+(\nu-H)A]
 +4\Re\mathcal A\operatorname{Tr}Z^*X+\tfrac12D(\delta,\delta)-\mathcal L .
\]
The 4 is two spin states times two conjugate blocks. The two traces of A and B agree **after averaging**. This is the correction in LB Theorem 4's proof. Its global sign assumptions and its conclusion are not being applied. Likewise LB Theorem 2's conclusion assumes (S), but its local density and kinetic estimates do not require it. The finite wave hypothesis supplies bounded reference potentials and finite kinetic energy for the compressions against any admissible state.

With \(u=\rho_A/\rho,\ t=\sqrt{\rho_B/\rho},\ s=\sqrt{\rho_\gamma/\rho}\), one has \(u\le Mn\) by \(A_k\le(\operatorname{Tr}A_k)P_k\). Set \(\eta_n=\sqrt{Mn}\). LB Lemma 2 gives \(1-s\le u+t\). For \(s\le1\), use \(h''\le16/9\), \(2ut\le\eta_n t^2+u^2/\eta_n\) and \(u^2\le\eta_n^2u\). For \(s\ge1\) use LB Lemma 3 part 1. This proves
\[
 \mathcal L\le\lambda\int r[(1+\eta_n)\rho_B+(\eta_n+\eta_n^2)\rho_A]+c\int\rho_B^{4/3}.
\]
The improved small-hole estimate comes from the proof of LB Theorem 2, not just the \(u/3\) in Lemma 3. At zero excitation the blocks and X vanish by positivity.

For \(e=\mathcal A\operatorname{Tr}KB\), set \(\mathcal E=2e\), \(T_B=2\mathcal A\operatorname{Tr}TB\), \(U=\sqrt{\rho_B}\). Differentiating the norm of the family of orbitals with their Bloch phases, or using the diamagnetic inequality for that family, gives
\[
 \|U\|_2^2=2n,\qquad \|\nabla U\|_2^2\le 2T_B,\qquad T_B\le\mathcal E+2\beta n.
\]
The gradient costs two because \(T=|G+k|^2/2\). With orthonormal Fourier coefficients, Hausdorff–Young and weighted Hölder give \(\|U\|_4^4\le(S_1/\Omega)(\|U\|_2^2+\|\nabla U\|_2^2)^2\). Equivalently the coefficient \(\ell^{4/3}\) norm is at most \(S_1^{1/4}\|U\|_{H^1}\), and the spatial norm adds \(\Omega^{-1/4}\). Hence
\[
 \int U^{8/3}\le (2n)^{2/3}(S_1/\Omega)^{1/3}
 [\mathcal E(2+(1+2\beta)/\kappa)]^{2/3}\le Ln^{1/3}\mathcal E .
\]
Here \(\mathcal E\ge2\kappa n\) contributes \((2\kappa n)^{-1/3}\) after division. Thus \(L=2^{2/3}(S_1/\Omega)^{1/3}(2\kappa)^{-1/3}(2+(1+2\beta)/\kappa)^{2/3}\).

Each of \(\rho_A,\rho_B\) has mass \(2n\). Absorb the leading B term in J. The remaining two diagonal terms are bounded below by
\[
 2e(1-cLn^{1/3})+2n d_n,\qquad d_n=\kappa_P-\lambda R(2\eta_n+\eta_n^2).
\]
Since \(\gamma^2\le\gamma\), \(XX^*\le B-B^2\) and \(X^*X\le A-A^2\). Taking positive form traces (truncate K first) proves \(\mathcal A\|K^{1/2}X\|_{HS}^2\le e\). Thus the absolute cross trace before multiplication by 4 is at most
\[
 (\mathcal A\|K^{-1/2}Z\|_{HS}^2)^{1/2}\sqrt e=\omega z,
 \qquad \omega^2=\kappa\mathcal A\|K^{-1/2}Z\|_{HS}^2\le r_{\rm res}^2,\quad z^2=e/\kappa\ge n.
\]
For \(d_{n_0}<0\), \(nd_n\ge nd_{n_0}\ge z^2 d_{n_0}\). For \(d_{n_0}\ge0\) discard the term. Keeping a positive \(\kappa_P\) contribution times \(z^2\) here would be unjustified. This gives precisely
\[
 b=\kappa(1-cLn_0^{1/3})+\min(0,d_{n_0}),\qquad
 \Delta E\ge\tfrac12D+2b(z-\omega/b)^2-2\omega^2/b. \tag{3}
\]
There is no requirement \(z^2\le n_0\). At \(\Delta E\le0\), \(z\le2\omega/b\), \(n\le n_1=4\omega^2/b^2<n_0\), \(D\le4\omega^2/b=n_1b\). Also \(\mathcal A\|\gamma-P\|_{HS}^2\le2n\) by expanding and using \(\gamma^2\le\gamma\).

**Sharpness of the drop constant.** In the cube with constant P prescribe \(H-\nu\) to have occupied diagonal 0, off-diagonal Z of fixed real magnitude \(z_0>0\) to one wave, and Q block \(K+\lambda r\). Set K to \(D_0\kappa\) on that wave with fixed \(D_0>1\), and \(T+\kappa\) on the remaining Q waves. These are admissible bounded changes to T for each model. As \(\kappa\to\infty\), \(\beta\) can stay bounded, \(\kappa_P=0\), \(b/\kappa\to1\) at fixed small \(n_0\), and \(\omega^2=z_0^2/D_0\). Rotate the occupied wave by \(-z_0/(D_0\kappa)\) toward the coupled wave. The linear trace changes by \(-2z_0^2/(D_0\kappa)+O(\kappa^{-2})\), both nonlinear remainders are \(O(\kappa^{-2})\) by uniform closeness to a positive constant, and \(z^2=D_0n\). Thus the fraction of the allowed drop tends to one, even with negative \(d_{n_0}\).

**Compactness.** If P does not already minimise, take a minimising sequence below its energy. Then \(\mathcal A\operatorname{Tr} TB\le(\kappa+\beta)n_1\), and \(\gamma\le2P\gamma P+2Q\gamma Q\) bounds the full kinetic energy uniformly. The dual of \(L^1(\text{zone};\mathfrak S_1)\) here is the essentially bounded **weak-star measurable** field space modulo null sets. A Bochner norm-measurability assertion for all bounded operator fields would be unwarranted. Equivalently extract on countably many matrix entries, testing positivity and the upper bound on a countable dense set against nonnegative zone functions. The separable predual gives subsequential weak-* compactness.

Finite diagonal sums of the kinetic trace converge, giving lower semicontinuity by monotone exhaustion. Outside a wave cutoff \(G'\), the mean mass is at most twice the mean kinetic trace divided by \((G'-\sup|k|)^2\) for large \(G'\), also for the limit. Therefore the finite trace tests recover exactly N. P itself is an integrable trace-class test, giving convergence of n. For any bounded measurable field F and cutoff \(\Pi\), split \(F-\Pi F\Pi=(1-\Pi)F+\Pi F(1-\Pi)\). HS Cauchy–Schwarz with \(\sqrt\gamma\) gives the spin-included error at most
\[
 4\sup_k\|F_k\|\sqrt{N\mathcal A\operatorname{Tr}(1-\Pi)\gamma}.
\]
The compressed field is a predual test. This handles V with no compactness or continuity in k, and the Fourier multipliers testing each spatial density coefficient.

The same gradient inequality bounds the square roots in periodic \(H^1\). Rellich compactness into \(L^p,\ p<6\), then squaring, gives strong density convergence for \(1\le q<3\) along a subsequence, identified by the Fourier tests. Take \(q=4/3\) for exchange and 2 for the Coulomb form with bounded nonzero Fourier multipliers. This proves existence.

**All competitors and the derivative.** The mean HS norm of P is \(\sqrt N\), so \(|n(\gamma)-n(\gamma_*)|\le\sqrt N\|\gamma-\gamma_*\|_{L^2_k HS}\) for every state. This gives precisely item 3. Even a distant competitor gives a segment inside the ball for small positive t by affinity of n. For endpoint densities \(a,b\ge0\) the absolute exchange difference quotient is bounded by \(\mu(a^{1/3}+b^{1/3})|b-a|\), integrable by Hölder. The derivative is valid at zero too. The linear term and Hartree derivative combine with it to give \(2\mathcal A\operatorname{Tr}H_*(\gamma-\gamma_*)\ge0\). Dividing by 2 proves item 4.

### 4. Theorem 2 without assuming a projector

Write \(r_*=\rho_*^{1/3}\), \(C_\alpha=(S_\alpha/\Omega)^{1/2}\), \(a=Mn_1\). For any such minimiser, LB Lemma 2 gives
\[
 |\sqrt{\rho_*}-\sqrt\rho|\le\sqrt{\rho_B}+a\sqrt\rho,\qquad
 |r_*-r|\le\rho^{-1/6}(\sqrt{\rho_B}+a\sqrt\rho).
\]
Indeed \(1-\sqrt{1-u}\le u\), and \(|x^{2/3}-1|\le|x-1|\) on \(x\ge0\). The two-variable version in the certificate needs positive second argument, as H1 provides. The estimate does not require \(a<1\). Using \(\int\rho=2N,\ \int\rho_B\le2n_1\) gives
\[
 \|r_*-r\|_2\le f=\rho_{\min}^{-1/6}\sqrt{2n_1}+a\Omega^{1/6}(2N)^{1/3}.
\]
With \(g=\min_{G\ne0}|G|\), squaring the Coulomb multiplier \(4\pi/|G|^2\) costs at most \(4\pi/g^2\) times the original multiplier. Thus \(\|V_H[\delta]\|_2\le v=\sqrt{4\pi n_1 b}/g\).

For normalized Bloch ψ, apply the previous Fourier bound to its periodic modulus with weight \(\alpha^2+|G|^2\). Diamagnetism gives
\[
 |\langle W\rangle|\le w(\alpha^2+2\langle T\rangle),\qquad w=C_\alpha(v+\mu f).
\]
On P, \(|\psi|^2\le M\rho/2,\ \|\rho\|_2\le R^{3/2}\sqrt{2N}\). Also
\(\int\rho|r_*-r|\le R\int\sqrt\rho(\sqrt{\rho_B}+a\sqrt\rho)\).
Consequently
\[
 w_P=\tfrac M2[R^{3/2}\sqrt{2N}\,v+\mu R(2\sqrt{Nn_1}+2Na)]
\]
bounds the absolute expectation there. For the **operator** norm needed later, take the \(L^2\) norm after multiplying W by ψ. The bound on \(\sqrt\rho|r_*-r|\) gives
\[
 \|WP\|\le U_P:=\sqrt{M/2}\,[R^{3/2}v+\mu R(\sqrt{2n_1}+a\sqrt{2N})].
\]
This last bound does not follow just by compressing W to P.

**Spectral and measurability details.** Already \(\rho_*\in L^3\) by the kinetic bound. The Coulomb potential is bounded by Fourier Cauchy–Schwarz from \(L^2\) density, and the cube root is in \(L^9\). In particular the added multiplication potential is in \(L^2\). It is infinitesimally operator-bounded relative to T uniformly in the bounded zone, by splitting off a bounded part and using \(H^2\hookrightarrow L^\infty\) on the small \(L^2\) tail. This gives self-adjoint operators on \(H^2\), uniformly lower bounded with compact resolvent. Measurability follows, for instance, by a resolvent Neumann series at sufficiently large negative parameter using the uniform relative bound and the diagonal free resolvent, then spectral calculus. Any uniformly bounded energy window from below up to a fixed upper cutoff has uniformly bounded rank by form comparison with \(T/2-C\). Its normalized eigenvectors have uniformly bounded kinetic energy and even \(H^2\) norms by the operator bound. These facts justify the projector competitor and the domain manipulations below.

On Q, \(T\le J+\beta\) and \(w\le1/2\) give
\[
 H_*-\nu\ge(1-2w)\kappa-w(\alpha^2+2\beta)=m_Q .
\]
On P the upper bound is \(-m_P=-\kappa_P+w_P\). Min–max using dimension and codimension N gives at every k
\[
 \epsilon_N(k)\le\nu-m_P<\nu+m_Q\le\epsilon_{N+1}(k).
\]
The middle distance is exactly the printed \(g_*=m_P+m_Q\). Neither individual margin must be positive. Choose the midpoint **once** as \(\nu_*\). It works even between different k. The rank-N spectral field \(P_*=\mathbf1_{H_*<\nu_*}\) is admissible by the preceding bounds. Item 4 permits it as a competitor. In a fibre eigenbasis the trace of \((H_*-\nu_*)(P_*-\gamma_*)\) is minus the sum of the distances from \(\nu_*\) times the holes below and occupations above. The distances are at least \(g_*/2\). Its integral is nonnegative, hence all such defects vanish a.e. Positivity of \(\gamma_*\) and \(1-\gamma_*\) then kills the off-diagonal entries too. No use of idempotence preceded this step.

Without (4), item 4 says that the state minimises a **linear** energy at a single mean charge. To see the common threshold, take the first energy where the integrated count of levels at or below it reaches N. The uniform rank bounds on finite windows and monotone limits give counts below and through the threshold bracketing N. Fill below, and use a common fractional occupation on any needed threshold space to construct a competitor. The same trace sign forces filling below and emptiness above a.e., leaving freedom on that space. Thus first variation alone does not generally rule out partial filling. A flat degenerate pair of lowest plane waves with half occupation each and constant density illustrates the linear variational condition.

### 5. Theorem 3, checking the forms separately

Read “assume also” cumulatively, with the same \(\alpha\), \(g_*>0\), uniform \(\zeta=\sup_k\|Z_k\|\) and \(j\ge\sup_k\lambda_{\max}(-PJP|_P)\), \(j\ge0\). They are finite by H1 and bounded V. No extra gap for J on the whole space, alignment of eigenbases, or positive lower bound on \(\rho_*\) is needed.

On maps from P to \(Q_*\), the equation for \(Y=Q_*P\) is
\[
 (H_*|_{Q_*})Y-Y(PH_*P|_P)=Q_*QH_*P.
\]
The spectrum on \(Q_*\) lies above that of the P compression by at least \(g_*\) by the preceding two bounds. For \(AY-YB=F\) the integral of \(e^{-tA}Fe^{tB}\) from 0 to infinity solves the equation and has norm at most \(\|F\|/g_*\) by this ordering. Finite-dimensional domain and the spectral gap also give uniqueness. Thus
\[
 \|Q_*P\|\le(\zeta+U_P)/g_*=\theta/2 .
\]
For equal finite ranks this equals \(\|P_*-P\|\), by the singular values of the overlap matrix. Repeating for the second minimiser gives \(\|P'-P_*\|\le\theta\) fibrewise for spectral representatives. Now A, B refer to comparison with \(P_*\). Then \(A\le\theta^2P_*\), and
\[
 n=\tfrac12\mathcal A\|P'-P_*\|_{HS}^2\le\tfrac12(2\sqrt{2n_1})^2=4n_1 .
\]
In the loss argument of §3 above replace \(\eta_n\) by \(\theta\), using the new hole bound. Where \(\rho_*=0\), LB Lemma 2 gives \(\rho_{P'}=\rho_B\), and \(c\rho_B^{4/3}\) covers the entire loss. At \(\theta=0\) the projectors already agree. The cross trace vanishes by spectral commutation.

**Empty form.** On a unit vector in \(Q_*\), \(\|P\psi\|\le\theta/2\), \(QJP=Z-\lambda QrP\). The two cross terms together therefore cost at most \(\theta(\zeta+\lambda R)\), giving
\[
 \langle J\rangle\ge d_Q:=\kappa(1-\theta^2/4)-\theta(\zeta+\lambda R)-j\theta^2/4 .
\]
Let \(w'=C_\alpha(v+3cf)\), \(y=w'(\alpha^2+2\beta)\), \(d=1-2w'>0\). Because \(\mu+\lambda(1+\theta)\le3c\) for \(\theta\le1/4\), the full-space form satisfies
\[
 J_2=H_*-\nu-\lambda(1+\theta)r_*
 \ \ge J-w'(\alpha^2+2T)-\lambda R\theta
 \ \ge dJ-y-\lambda R\theta .
\]
Thus \(J_2\ge\kappa_2=d\,d_Q-y-\lambda R\theta\) on \(Q_*\). Globally \(dT\le J_2+d\beta+y+\lambda R\theta\le J_2+\beta_2\), where \(\beta_2=\beta+y+\lambda R\theta\). The larger printed constant is safe.

**Occupied form.** On a unit vector in \(P_*\), \(\langle H_*-\nu\rangle\le-\kappa_P+w_P\) by the upper edge. Since \(J=H_*-\nu-W-\lambda r\), for \(x=w'(\alpha^2+2\langle T\rangle)\) one has
\[
 \langle T\rangle\le\langle J\rangle+\beta\le w_P+x+\beta,
 \qquad x\le(y+2w'w_P)/d .
\]
The extra cost of replacing \(r_*\) by r in the hole penalty is at most \(\lambda(\theta+\theta^2)C_\alpha f(\alpha^2+2\langle T\rangle)\le x\). This x is charged once. Its earlier role was to bound the kinetic energy. Hence
\[
 \nu-H_*-\lambda(\theta+\theta^2)r_*\ge
 \kappa_3=\kappa_P-w_P-\lambda R(\theta+\theta^2)-(y+2w'w_P)/d
\]
on \(P_*\). No sign restriction on \(\kappa_3\) in isolation is needed.

**Closing the comparison.** With \(\mathcal E_2=2\mathcal A\operatorname{Tr}J_2B\ge2\kappa_2 n\),
\[
 2n+2T_B\le\mathcal E_2[2+(d+2\beta_2)/\kappa_2]/d .
\]
Increasing d to 1 **in the numerator only** gives exactly the printed
\[
 L_2=2^{2/3}(S_1/\Omega)^{1/3}(2\kappa_2)^{-1/3}
 \left[(2+(1+2\beta_2)/\kappa_2)/d\right]^{2/3}.
\]
The first smallness test on \(cL_2(4n_1)^{1/3}\) permits replacing \(\mathcal E_2\) by its lower bound. The second makes \(2n[\kappa_2(1-cL_2(4n_1)^{1/3})+\kappa_3]\) strictly positive for \(n>0\). Equal energies force equality of the projectors a.e.

**Other self-consistent states.** The same comparison actually excludes another state in the ball satisfying item 4 **and** \(E\le E(P)\). Inequality (3) then gives all the smallness bounds, Theorem 2 gives the spectral description, and applying the strict comparison in both orders would give contradictory signs. I have not inferred exclusion of higher-energy Aufbau solutions throughout the ball. If self-consistency means mere commutation, there are easy higher-energy solutions. In the first cube example replace P by another plane wave on a zone subset of small positive measure below \(n_0\). The density and H are unchanged and the state commutes with H, but it is excited. All results concern the fixed closed-shell, same-period functional. LB §9 discusses extra input for spin and does not supply a spin conclusion here.

### 6. Supercells and global minimality

**What scales.** For exact folding into a sublattice of index \(\mathcal L\), with the external operator folded too, primitive-periodic operators split into \(\mathcal L\) blocks at the old momenta. Bloch representatives must be transported by the appropriate reciprocal-wave shifts. A pointwise claim on zone boundaries requires consistent choices. Integrated counts are unaffected. The folded density is unchanged, \(N_{\rm sc}=\mathcal L N\), \(M_{\rm sc}\le M\) by averaging the normalized diagonals, and (1) keeps its constants. The normalized new zone integral of a block sum is \(\mathcal L\) times the old average. In particular
\[
 \omega_{\rm sc}^2=\mathcal L\omega^2
\]
for the same \(\kappa,\nu\), and similarly for n of a folded competitor. General supercell competitors need not be block diagonal. Their n already counts pairs per supercell.

The ratio \(S_{1,\rm sc}/\Omega_{\rm sc}\) is an average over reciprocal cosets of \(\Omega^{-1}\sum_G(1+|G+q|^2)^{-2}\). This continuous positive function has uniform positive lower and finite upper bounds on a primitive reciprocal cell. Thus a common small \(n_0>0\) works for the first two tests in (2), and the first test also bounds \(n_0\) from above uniformly. Since \(b\le\kappa\), fixed nonzero primitive \(\omega\) eventually violates the last test. For fixed size with the first two inequalities secured, the primitive threshold is \(b_{\rm sc}\sqrt{n_0}/(2\sqrt{\mathcal L})\). This does not assert that a better trial projector with all needed margins can always be found. If \(\omega=0\) there is no such failure. Small mean residual alone gives no uniform small \(\zeta\) for Theorem 3.

**A uniform consequence around the solution.** Under the primitive Theorem 3 hypotheses, fold the *solution* \(P_*\). It commutes with its folded H and has \(2P_{*,k}(x,x)\le C\) uniformly by the eigenvector bound above, also after folding. On \(Q_*\), \(J_0=H_*-\nu-\lambda r_*\ge J_2\) has lower bound \(\kappa_2\) and \(dT\le J_0+\beta_2\). On \(P_*\) the hole margin is \(\kappa_P-w_P\). Their sum is positive by the last uniqueness test. For an arbitrary supercell competitor with n holes, \(\rho_A\le Cn\). For \(u=\rho_A/\rho_*\le1\) use \(r_*u\le(Cn)^{1/3}\). In the small-s loss estimate use
\((t+u)^2\le(1+\varepsilon)t^2+(1+1/\varepsilon)u^2\).
Treat vacuum as before. With \(\bar L_2\) a uniform upper bound obtained from the coset estimate, the resulting lower bound on the energy difference divided by \(2n\) is
\[
 \kappa_2(1-c\bar L_2 n^{1/3})+\kappa_P-w_P
 -\lambda\varepsilon\|r_*\|_\infty
 -\lambda(1+1/\varepsilon)(Cn)^{1/3}
\]
for small n with the kinetic coefficient nonnegative. Choose \(\varepsilon>0\) small, then n small, independently of size. This is strict local minimality for a uniform number of excited pairs **per supercell** around the folded solution. It does not put that solution within a fixed supercell ball around a nonexact folded P.

**A counterexample for a uniform radius per primitive cell.** Here is a direct construction also verifying the ground-state warning. It uses the freedom of bounded nonlocal V, as in the concentrated-wave idea in LB §14. The large finite number of waves avoids delicate numerical integrals.

In the first cube example set \(m=10^{15}\) and change the levels of \(G=2\pi(10j,0,0)\), \(1\le j\le m\), to 2 at every primitive k. This is still a uniformly bounded change to T since m is fixed. The same \(\nu,\kappa_P,\kappa\) work since \(2-1/4-\lambda 2^{1/3}>1/2\). A very large finite \(\beta\) suffices. All three tests still pass for sufficiently small \(n_0\), with zero residual.

Take any odd side length L in primitive units, volume \(L^3\), and omit the common supercell Bloch phase. At each new k remove one occupied vector and add one empty vector, respectively
\[
 \psi=L^{-3}\sum_{|a_i|\le (L-1)/2}e^{2\pi i a\cdot x/L},
 \qquad \psi S,\quad S=m^{-1/2}\sum_{j=1}^m e^{2\pi i\,10j x_1}.
\]
The first sum is over integer triples. Both vectors are normalized by Fourier orthogonality. The occupied folded waves are exactly these low indices, and the shifted packets are disjoint and all at level 2. Thus \(n_{\rm sc}=1\), the linear energy cost is 4, and \(\delta=2|\psi|^2(|S|^2-1)\). The new density is \(2F\) with \(F=1+|\psi|^2(|S|^2-1)\).

For Fourier coefficients normalized by volume, those of \(\delta\) have magnitude at most \(2/L^3\). They occur around \(10h e_1\), \(0<|h|<m\), in ordinary cycles per unit length, with offsets \(a/L,\ |a_i|<L\). These clusters are disjoint, each with at most \(8L^3\) modes and frequencies of modulus at least \(9|h|\). Therefore
\[
 \tfrac12 D\le {16\over81\pi}\sum_{h\ne0}h^{-2}<0.21 .
\]
On \(|x_1|\le1/(20m),\ |x_2|,|x_3|\le1/2\), the finite geometric sums give \(|\psi|^2\ge(2/\pi)^6,\ |S|^2\ge(2/\pi)^2m\), using \(\sin t\ge2t/\pi\) on \([0,\pi/2]\). Since \(|\psi|\le1\), \(F\ge(2/\pi)^8m\) there. The tangent loss integrand \(F^{4/3}-4F/3+1/3\) is everywhere nonnegative and at least \(F^{4/3}/2\) on this region. Hence the exchange loss is at least
\[
 c2^{4/3}[(2/\pi)^8m]^{4/3}/(20m)>75 .
\]
The total energy decreases, including at \(L=1\). For large L the number of excitations per primitive cell is \(L^{-3}\), tending to zero, and so is the squared HS distance per primitive cell, \(2L^{-3}\). Thus even exact self-consistency and every test here cannot give a size-independent local ball in those intensive metrics in general. This construction says nothing about a specific physical material.

### 7. Fixed smooth nonnegative core

At each point let q be the fixed core, \(u,v\) two **valence** densities and \(D_v=v-u\). For \(c(u+q)^{4/3}\) the nonnegative tangent remainder is
\[
 {4c\over9}D_v^2\int_0^1(1-t)(u+tD_v+q)^{-2/3}\,dt .
\]
The factor \(1-t\) matters for the value. For identical endpoints set the remainder to zero. At an isolated zero endpoint the singularity is integrable, or take a decreasing positive regularization. This proves pointwise domination by the bare loss, including vacuum. Consequently all bounds majorizing that loss by the old **valence** A, B, interference or kinetic expressions survive, at P and at \(P_*\). The same domination holds for second-derivative costs where defined. An equality identifying the shifted loss with the old \(c\rho^{4/3}h(s)\) would be wrong.

Use the true derivative \(-\mu(\rho+q)^{1/3}\) in H, and likewise at the solution. One may keep the conservative subtraction \(\lambda\rho^{1/3}\) in J and the valence penalties throughout. Separately, concavity gives
\[
 |(v+q)^{1/3}-(u+q)^{1/3}|\le|v^{1/3}-u^{1/3}|.
\]
Thus the f, W, \(w_P\), \(U_P\) and \(w'\) **upper bounds** survive with the new input data. The form, gap and uniqueness arguments then work as before. Existence and the derivative use the same compactness and domination with q added. No adjustment to the valence charge, M or Bloch ranks is justified by the core.

Neither the residual nor the actual combined Hartree-minus-exchange perturbation is a Taylor loss. For example, a nonconstant smooth nonnegative core added to the first cube model generally couples the constant wave to Q and makes the formerly zero residual positive. Even the norm of W need not decrease. At uniform density 1 in a rectangular cell of volume 2 choose one reciprocal vector with \(|G|^2=9\pi/c\). For a perturbation \(\epsilon\cos(G\cdot x)\), the Hartree and bare exchange derivatives cancel to first order. A positive constant core breaks that cancellation. These densities are realized by normalized square-root orbitals. The original margins, \(b,n_1\), absolute energy and spectral tests cannot simply be carried over.

In §5 one may approximate the **shifted** root using \(d=p^3-(\rho+q)\) and the shifted tangent, still using the valence density in the HS trace. If the J penalty stays valence based, approximate it separately. Alternatively take a valence p and use \((p^3+q)^{1/3}\) for the derivative and the shifted energy tangent at \(p^3+q\). The old valence error bounds follow by the two dominations above, though polynomial evaluation may be lost. Using the unshifted energy formula unchanged fails even when \(p^3=\rho\) and q is a positive constant.

## Tested in floating point

I used Python's standard library, with double precision, analytic two-by-two eigenvalues, and periodic trapezoidal sums for fractional powers. These are finite Galerkin and sampled-zone tests. No sampled matrix gap is treated as a proof of an infinite-basis or whole-zone gap. Each run took under 15 seconds here. I found no violation beyond roundoff.

### Real models and adversarial rotations

Seed 987623, 4,500 models proposed. The cell is a cube of side 0.5 to 1.8, with two to four equally weighted transverse momenta \(k_y=g(j-(m-1)/2)/m\), \(0\le j<m\), and real basis \(1,\sqrt2\cos(gx)\) divided by \(\sqrt\Omega\). The kinetic diagonal is \((k_y^2,k_y^2+g^2)/2\). P is a rotation, random in \([-0.6,0.6]\) or special constant or mixed cosine choices. In its basis I prescribed
\[
 H-\nu=\begin{pmatrix}-\kappa_P&Z_k\\ Z_k&K_k+\lambda\langle Q,rQ\rangle\end{pmatrix}
\]
where the bottom expectation uses the normalized complementary vector. I formed J separately, took \(\beta\) from the largest eigenvalue of \(T-J\) and 0, and j from the negative occupied block. For M one may bound the largest individual diagonal by the smallest mean diagonal using extrema of quadratics in \(\cos(gx)\). I used this bound or direct bounds for the special choices. I used \(\alpha=1\) and the conservative \(S_1\le1+(4\pi^2+\pi^4/45)/g^4\) by counting \(24s^2+2\) integer points on max-norm shell s.

Ordinary draws had \(\kappa\) log-uniform between \(10^{1.5}\) and \(10^{3.5}\), \(K_k/\kappa\) from 1 to \(10^{1.8}\), one equal to 1, \(\kappa_P\) zero or in \([0.1,10]\), \(n_0\) log-uniform from \(10^{-6}\) to 0.1, and \(|Z_k|\le0.36\kappa\sqrt{n_0}\). I checked (2) before testing. Trials included angles \(-Z_k/K_k\), random signed rotations, and mixed states with independently distributed hole and particle masses of equal mean. For masses h and p I sampled the cross entry in magnitude up to \(\sqrt{\min((1-h)p,h(1-p))}\), so fibre traces could differ. I also iterated the lowest spectral projector for up to 18 updates, including 3,571 trials with final angular change below \(2\cdot10^{-12}\). This tests approximate fixed points without assuming minimality.

I evaluated \(\Delta E\) by the linear trace with H, plus the Coulomb quadratic and minus the scalar tangent remainder, using log1p and expm1 near equality. For density change \(d_1\cos(gx)+d_2\cos(2gx)\), the Hartree coefficients are \(v_s=4\pi d_s/(sg)^2\) for \(s=1,2\), and \(D=\Omega\sum_s d_sv_s/2\). I used 96 spatial nodes. For W alone I used the sharper trial-specific inputs n and D in place of \(n_1,n_1b\), valid by the same proof. For Theorem 3 I used the printed constants and checked all its tests, \(n\le n_1\) and \(D\le n_1 b\), then used the exact lower and upper eigenspaces of the **trial** \(H+W\) for the two forms. These form checks only require the input bounds and these spectral subspaces.

| Quantity as a fraction of its bound, maximum | Result |
|---|---:|
| \(2bz^2/(\Delta E-D/2+4\omega z)\), 21,571 comparisons | 0.999850896 |
| Same with \(d_{n_0}<0,\ z^2>1.01n\), 13,763 comparisons | 0.999850896 |
| Actual energy drop divided by \(2\omega^2/b\) | 0.999850769 |
| Square-root density difference, pointwise | 0.99999243 |
| Hartree norm divided by v | 1.0000000000000002 |
| Cube-root difference norm divided by f | 0.66665239 |
| W norm in spatial \(L^2\) divided by \(v+\mu f\) | 0.31473618 |
| Absolute W form relative to \(w(1+2T)\), maximized over vectors | 0.18593263 |
| Absolute occupied expectation divided by \(w_P\) | 0.05691682 |
| Full multiplication norm on P divided by \(U_P\) | 0.17745083 |
| Projector distance divided by \(\theta/2\), 38,462 fibre comparisons | 0.99854236 |
| x divided by \((y+2w'w_P)/(1-2w')\) | 0.97349366 |
| \(\kappa_2\) divided by actual empty form | 0.99998307 |
| \(\kappa_3\) divided by actual occupied form, 9,706 positive-bound cases | 0.99911975 |
| Largest eigenvalue of \((1-2w')T-J_2\) divided by \(\beta_2\) | 0.99996644 |

Large baseline gaps can make the form ratios look close even with loose perturbation estimates. For empty and occupied form values q and p, the largest fractions \((\kappa-q)/(\kappa-\kappa_2)\) and \((\kappa_P-p)/(\kappa_P-\kappa_3)\) were only 0.01077 and 0.16437, respectively, including negative \(\kappa_3\) cases.

The closest drop used side 1, constant P, two k, \(\kappa=10^6,\ K=(10^6,5\cdot10^6),\ Z=(0.001,300),\ \kappa_P=0,\ n_0=10^{-6}\). I obtained \(b=999850.9823,\ \omega=94.86833,\ n_1=3.60107\cdot10^{-8}\), \(n\) about \(1.8\cdot10^{-9}\), and \(z^2/n\) about 5. The direct rotations already gave 0.9998507686954 of the allowed drop. A rerun of the first 1,000 models with 384 nodes gave the same maximum drop fraction to 12 decimals, with 4,795 state comparisons.

### Complex tests and algebraic checks

* Seed 163, 1,500 rank-two tests in four waves of indices 0 through 3 on a unit cube, three equally weighted k. P occupies the first two waves. Random complex orthonormal bases on P and Q formed two coupled pairs per fibre, with \(K\) eigenvalues from 400 to 4,000, \(\kappa=\beta=400,\ \kappa_P=0\). Couplings had magnitude at most \(0.28\kappa\sqrt{n_0}\). I used random complex rotations or empty amplitudes \(-Z/K\). I cancelled the Hartree term on both sides of (3), using 64 nodes for exchange. The maximum (3) ratio was 0.99249483. In 96,000 scalar tests with added core in \([0,10]\), the largest shifted-to-bare tangent loss ratio was 0.99999308.
* For two rank-two projectors I rotated within \(\theta/2\) of a common reference, sometimes with opposite angles, sometimes in independent complex bases. I formed the densities of the projected and complementary components directly. In 24,000 point comparisons the largest hole fraction relative to \(\theta^2\rho_*\) was 0.99451024 and the largest local exchange loss relative to the full two-projector pointwise bound was 0.93648383. The frame density error reached 0.99996681 of its bound using singular-basis Gram errors in \([-0.2,0.2]\).
* For 30,000 real two-by-two tests I set the first diagonal to \(-p\le-h\), the second to \(t-z^2/(p+t)\) plus nonnegative slack, including equality cases. The largest \((t-QJQ)(t+h)/z^2\) was \(1+4.24\cdot10^{-13}\) from subtraction at equality. For 30,000 complex two-plus-two tests at \(t=0\), I used occupied block \(-D\) for positive diagonal D, coupling B, and complementary block \(-BD^{-1}B^*\) plus a positive rank-one matrix. The maximum analogous ratio was 0.99996425. A separate 30,000 random diagonal-weight compression test reached 0.999999999994 of the inverse bound. Both scalar p bounds attained equality to roundoff at \(\rho=0\) among 30,000 tests normalized to \(p=1\).

## Believed and unchecked

The proof checks support the local interval, gap and uniqueness in the usual a.e. state space. The finite-verification discussion needs additional information before it certifies a numerical instance. I would expect polynomial surrogates with rigorous remainders to be useful for structured input, but have no basis to say whether the absent programs supply those remainders. I did not check the original helium or argon computations, the reported 88% run, external references, general spin or correlation extensions, or any priority or open-problem claim. The floating tests do not verify the continuum hypotheses. The mathematical conclusions above use the specified LB ingredients and the direct arguments given here.
