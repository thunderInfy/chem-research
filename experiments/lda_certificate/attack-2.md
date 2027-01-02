| Passage | Verdict | Reason |
|---|---|---|
| §5 Lemma 2, (6) and the finite check | HOLDS AFTER REPAIR | The bound is sound. The matrix data need measurability. Rationality and Gauss exactness require qualifications. |
| §4 Theorem 4 | HOLDS | The folded diagonal and the reciprocal sum per volume are averages. The loss estimate needs no positive lower bound on the folded density. |
| §4 Example | HOLDS | A single bounded potential works for all sizes. The energy change is below −71.09 Ha per supercell for every odd side length. |
| §5 Density, non-polynomial terms and weights | HOLDS AFTER REPAIR | All displayed inequalities hold. Exact input moments are needed for the exact-coefficient claims. The energy line encloses exchange alone, and replacing the projector also requires a one-body estimate. |

## 1. Lemma 2

### What needs repair

**Line 147.** “P = US^{−1}U\* is rational in k, not polynomial, so Gauss quadrature is not exact for ω².”

There is no polynomial hypothesis on U in the setting or in the lemma. With polynomial U the adjugate formula gives rational entries, possibly constant. Even a genuinely nonpolynomial P does not imply inexact quadrature of the scalar integrand. The inverse of K is another source of nonpolynomial dependence.

Here is one family of counterexamples on the unit cube, with the centred zone. In the constant and first nonconstant plane waves take the column \(U=(1,t)^T\), with \(t=k_1/(2\pi)\). Then \(S=1+t^2\), \(\varepsilon=1/4\), P is genuinely rational, and the odd cross term averages out so \(\rho=2\). Prescribe H on this block as \(3(SI-UU^*)\), and as T on the rest. As in the example below this costs a uniformly bounded V. With \(\nu=1/4\) the gap in (1) is ample and a finite \(\beta\) exists. Yet \(Z=0\), and every Gauss rule integrates zero exactly. Taking \(t=0\) gives polynomial P. Taking \(t=\operatorname{sgn}(k_1)/2\) instead gives measurable, nonrational P under the same hypotheses.

**Repair.** For polynomial U the projector is rational in general. Polynomial exactness of a Gauss rule cannot in general be invoked for \(\omega^2\).

**Line 149.** “For any N×N matrices Λ(k) and R_p := H_pU−UΛ,” followed by (6).

Read literally this need not define an integral. Take the preceding constant P with unit column U, exact density and cube root, and scalar \(\Lambda=1_A\) for a nonmeasurable subset of the zone. The trace integrand is \(1_A/D_0\), where \(D_0\) is the constant-wave entry of D. Measurability of P alone also need not give measurability of a chosen frame.

**Repair.** Require measurable U and Λ, or at least measurability of the integrand, with a finite integral for a useful bound. Take the approximating potentials real as in the density construction below. For complex multiplication the norm identity would use \(|X|^2\).

### Independent proof of (6)

Let \(d_* = \kappa-s(\kappa+\beta)>0\). The fixed diagonal has entries
\[
 D_G=d_*+\tfrac{s}{2}\inf_{k\text{ in zone}}|G+k|^2 .
\]
Take the minimum on the closure if using half-open representatives. There is **no k left in D**. In contrast, \(D_s(k)=d_*+sT_k\) varies with k. The strict range for s already gives uniform positivity.

By (H1) P preserves \(H^1\) and \(H^2\), and the columns of U are finite waves. J is T plus a bounded perturbation. K is the positive operator of the restricted closed form on \(Q L^2\) with form domain \(H^1\cap\operatorname{Ran}Q\). This domain is dense there by projection. Convex combination of the two lower bounds on K gives \(k[v]\ge D_s(k)[v]\ge D[v]\) on that domain. For \(s>0\), \(D_G\) grows comparably to \(1+|G|^2\) since the zone is bounded, so its form domain is \(H^1\). For \(s=0\) it is all of \(L^2\).

Thus in line 155 the first supremum is over the restricted form domain and the second over \(\mathcal D(D^{1/2})\). Completing squares, with maximisers \(K^{-1}Qr\) and \(D^{-1}r\), gives
\[
 \|K^{-1/2}Qr\|^2\le \|D^{-1/2}r\|^2 \quad(r\in L^2).
\]
The unrestricted wording in the display is harmless with this convention. No commutation between Q and D is required.

The orthonormal frame \(US^{-1/2}\) and \(QU=0\) give
\[
 \|K^{-1/2}QH_pP\|_{HS}^2
 =\|K^{-1/2}QR_pS^{-1/2}\|_{HS}^2
 \le (1-\varepsilon)^{-1}\sum_i\|D^{-1/2}(R_p)_i\|^2 .
\]
For the remainder, \(\sqrt\kappa\|K^{-1/2}QXP\|_{HS}\le\|XP\|_{HS}\), whose squared right side averages to \(\frac12\int\rho X^2\). Minkowski in the zone-averaged Hilbert–Schmidt norm gives (6). The proof works in the infinite basis even if \(VU\) has infinitely many nonzero rows.

### Exactness and the enclosure list

**Line 159.** “If V is local, or polynomial in k, and U, Λ are polynomial in k, then so is each entry of R_p, and Gauss quadrature is exact for every finite set of waves.”

This holds for a **sufficiently high order** rule on the actual integration domain, with “local” meaning a fixed physical multiplication potential. For a finite row set \(I\) the integrand is
\(\sum_{G\in I,i}|(R_p)_{Gi}|^2/D_G\).
Only finitely many input columns of the plane-wave matrix of V enter each row. For uniform polynomial degrees a row degree bound is
\(d=\deg U+\max(2,\deg V,\deg\Lambda)\).
Complex conjugation on real k preserves polynomiality. On an affine box, tensor Gauss with \(2r-1\ge 2d\) per coordinate suffices. A polyhedral zone can be triangulated and integrated with polynomial-exact rules, accounting for the Jacobians. A tensor rule on a box with a zone indicator lacks this justification. A piecewise choice of representatives may also require subdivision.

If an arbitrary fixed rule is meant, the constant P example with \(\Lambda=k_1\) has trace \(k_1^2/D_0\), mean \(\pi^2/(3D_0)\), and one-point value zero. If “local” only means multiplication separately in each fibre, adding \(1_{k_1>0}I\) to a multiplication potential spoils polynomiality. Such a family is not a local physical potential. The minimal clarifications are the degree, domain and meaning of locality above. Using \(D_s(k)^{-1}\) in place of \(D^{-1}\) would generally destroy the argument.

**Line 159.** “To be enclosed: ε; the finite sum; the rest of the sum over G, as V has infinitely many waves; X; κ and β. None of them needs S^{−1}.”

For (6) with exact input data this accounts for the analytic contributions, provided X includes the **density weight** in its norm. Certify s and lower bounds for the diagonal entries from consistent constants in (1), the polynomial coefficients and moments, and a tail for **all** omitted rows. V may have finite support. Conversely, omitted rows of \(TU,U\Lambda,pU,V_H[\tilde\rho]U\) must also be counted unless the finite set covers them. In the one-point counterexample above, omitting the constant wave loses the entire sum even though \(VU\) has just one row. For a literal finite-support V one can also take \(V=0\), constant P, exact density and cube root, \(\nu=1/4\), and \(\Lambda=0\). Then (1) holds for suitable margins on the unit cube and the residual has only a constant-wave row, nonzero almost everywhere. Once all other supports are included, a simple tail bound is
\[
 \frac{N(1+\varepsilon)\sup_k\|V_k\|^2}{\inf_{G\notin I}D_G}.
\]
It decays for expanding cutoffs if \(s>0\). At zero one may need separate tail information for accuracy. Abstract boundedness gives no numerical value for the norm.

For \(V=V_{\rm pol}+Y\) form the polynomial residual with \(V_{\rm pol}\) only. The extra term is at most \(\sqrt N\sup\|Y_k\|\) by the same contraction as for X. Use the **true** (1), allowing for Y there too. The list is limited to (6). A check of all of (1) also needs \(\nu,\kappa_P\) and proof of the spectral and form bounds, and Theorem 3 separately needs the uniform \(\zeta,j\), among other data. An averaged residual cannot certify a supremum. Bounds can avoid evaluating \(S^{-1}\), for example by using \((1-\varepsilon)^{-1}\) and testing compressed forms on U with metric S.

## 2. Theorem 4

I found no fault.

**Uniform inputs.** Write \(r=\rho^*\), \(d=1-2w'>0\), \(m_P=\kappa_P-w_P\). In the primitive cell finite kinetic energy gives \(\sqrt r\in H^1\), hence \(r\in L^3\), \(r^{1/3}\in L^9\), and \(V_H[r]\in L^\infty\) by the nonzero-mode Fourier bound below. The exchange form is infinitesimally kinetic-form bounded uniformly in k, by Hölder and interpolation between \(L^2\) and \(L^6\) for the orbital (k is bounded). Thus \(H^*\ge T/2-C_0\). The uniform occupied upper energy \(\nu-m_P\) gives an \(H^1\) bound and the levels are bounded below too. For an occupied normalised eigenvector, \(r^{1/3}\psi\in L^2\) uniformly by \(L^9\cdot L^{18/7}\). The equation now bounds \(T_k\psi\) in \(L^2\), hence \(\psi\) in \(H^2\subset L^\infty\). Sum the squares of N such eigenvectors. This gives finite C at **every** k for the spectral representative and \(0<R^*\le C^{1/3}\). No uniform supercell embedding constant was used.

**Folding.** Let \(l=\mathcal L\), and take the l cosets q of the primitive reciprocal lattice in the supercell reciprocal lattice. For a supercell momentum K use representatives \(k_q=K+q\) reduced into the primitive zone, shifting the periodic part by the corresponding reciprocal phase. The isometry on each block multiplies a primitive orbital by \(l^{-1/2}e^{i(k_q-K)\cdot x}\). Distinct blocks are orthogonal by the character sum on the l translates. Consequently
\[
 2P^*_{\rm sc,K}(x,x)=l^{-1}\sum_q2P^*_{k_q}(x,x),\qquad
 \frac{S_{1,\rm sc}}{l\Omega}=\frac1l\sum_q\frac1\Omega\sum_G(1+|G+q|^2)^{-2}.
\]
The first average is at most C and its zone mean is r by tiling. The second is at most \(\bar S_1/\Omega\), finite by periodicity in q and a uniform summable \(O(|G|^{-4})\) tail on a compact zone. The raw sum need not stay bounded. The Coulomb potential of the repeated density is unchanged because only primitive modes occur and the same zero mode is removed.

T, the folded V, \(H^*,P^*,J_0,J_2\) are direct sums in this representation. The primitive estimates of lines 88–90 give on the folded empty space
\[
 J_0=J_2+(8/9)c\theta r^{1/3}\ge\kappa_2,\qquad dT\le J_0+\beta_2,
\]
and \(\nu-H^*\ge m_P\) on the occupied space. The common spectral separation survives taking the union of the block spectra. These are form bounds, even though \(J_0\) need not commute with \(P^*\). All constants in (5) are primitive bounds. In particular one does not recompute \(w'\) using the small reciprocal spacing of a large supercell. For the preliminary observation in line 104, the unnormalised fibre HS square adds across blocks, giving \(l\omega^2\) after averaging. The second test in (2) already bounds \(n_0\) for fixed parameters since the folded M is at least 1 and R is unchanged.

**General competitors.** Below write P for the folded \(P^*\). For a positive contraction \(\gamma\), \(0\le A\le P\), \(B\ge0\), and only the averages of their traces need agree. The inequality \(A_K\le (\operatorname{Tr}A_K)P_K\) gives \(\rho_A\le\min(r,Cn)\). Projecting the columns of \(\sqrt\gamma\) into the two spaces gives vectors at x, with the column sum and zone mean in their norm. Their squared norms including spin are \(r-\rho_A\) and \(\rho_B\), and the squared norm of their sum is \(\rho_\gamma\). This retains all coherence, including between distinct q. The linear off-diagonal term vanishes because \([P,H^*]=0\). No diagonalisation of the competitor in q or restriction to projectors is justified or needed.

For \(r>0\) set \(a=\rho_A/r\), \(b=\rho_B/r\), \(s=\sqrt{\rho_\gamma/r}\). The loss is \(cr^{4/3}h(s)\), with \(h(s)=s^{8/3}-(4/3)s^2+1/3\). For \(s\le1\) the reverse triangle inequality gives \(1-s\le a+\sqrt b\). Since \(h(1)=h'(1)=0\) and \(h''\le16/9\) here,
\[
 h(s)\le(8/9)(a+\sqrt b)^2\le(8/9)[(1+e)b+(1+1/e)a^2]\quad(e>0).
\]
For \(s\ge1\) use \(s\le1+\sqrt b\) and monotonicity. The difference \((8/9)t^2+t^{8/3}-h(1+t)\) starts with value and slope zero and has second derivative \((40/9)[1+t^{2/3}-(1+t)^{2/3}]\ge0\). This proves line 116. The potentially singular factor satisfies \(r^{1/3}a\le\rho_A^{1/3}\le(Cn)^{1/3}\). At zero density the occupied vector vanishes, so the loss is exactly \(c\rho_B^{4/3}\).

**Kinetic term and strictness.** Put \(E_0=2\fint\operatorname{Tr}J_0B\ge2\kappa_2 n\), \(T_B=2\fint\operatorname{Tr}TB\). Membership in the kinetic form domain is preserved by the folded projection. Then \(dT_B\le E_0+2\beta_2 n\). For \(u=\sqrt{\rho_B}\), differentiation of the norm of the orbital family with Bloch phases gives \(\int|\nabla u|^2\le2T_B\). Hölder and the Fourier estimate of LB Theorem 2 yield
\[
 \int\rho_B^{4/3}\le(2n)^{2/3}(\bar S_1/\Omega)^{1/3}(2n+2T_B)^{2/3},
 \qquad 2n+2T_B\le\frac{2+(1+2\beta_2)/\kappa_2}{d}E_0 .
\]
Using \(E_0^{-1/3}\le(2\kappa_2n)^{-1/3}\) for \(n>0\) gives exactly \(\bar L_2 n^{1/3}E_0\).

Drop the nonnegative Hartree remainder and absorb the base \((8/9)cr^{1/3}\rho_B\) in \(E_0\). With both density integrals equal to \(2n\), the result divided by \(2n\) is bounded below by
\[
 \kappa_2(1-c\bar L_2 n^{1/3})+m_P
 -(8/9)c\{eR^*+(1+1/e)(Cn)^{1/3}\}.
\]
The first condition in (5) ensures the correct direction when replacing \(E_0\) by its lower bound. Minimise the braces with \(e=(Cn)^{1/6}/\sqrt{R^*}\). The resulting lower bound decreases in n and its limit at zero is \(\kappa_2+m_P\ge\kappa_2+\kappa_3>0\). This proves existence of a uniform positive radius and strictness throughout it. At \(n=0\), positivity forces \(A=B=0\) almost everywhere and \(X^*X\le A-A^2\) forces \(X=0\). Uniqueness is in this neighbourhood, modulo null sets.

## 3. Example

I found no fault.

**Potential and tests.** Fix \(m=10^{15}\) once for all sizes. Use \([-\pi,\pi)^3\) and its scaled version for the supercell. Write \(t_G=|G+k|^2/2\), \(a_0=(4/3)c2^{1/3}\). The following diagonal multiplier realises the prescription since \(V_H[2]=0\).
\[
 V_k(G)=a_0+
 \begin{cases}
 -t_0 & G=0,\\
 2-t_G & G=2\pi(10j,0,0),\quad 1\le j\le m,\\
 0 & \text{otherwise}.
 \end{cases}
\]
This is a constant plus a finite-rank correction with measurable real entries bounded uniformly by \(a_0+2+2\pi^2[(10m+1/2)^2+1/2]\). There is no continuity or time-reversal hypothesis. On a zone face use the chosen representative, with reciprocal relabelling if changing charts. The lower bound for any nonzero free G holds even on the closed cube since some component of \(G+k\) has modulus at least \(\pi\). No free wave can drop below 2.

Set \(b_0=(8/9)c2^{1/3}\). The empty edge of J is \(7/4-b_0\in(0.922866012134,0.922866012135)\), and the occupied value is \(-1/4-b_0\). One can take \(\beta=10^{34}\) since the maximum modified kinetic energy is below \(1.974\cdot10^{33}\). Thus (1) holds with the stated constants. (H1) gives \(M=1,R=2^{1/3},\rho_{\min}=2\). For example \(S_1\le1+52/(2\pi)^4<2\) by counting \(24j^2+2\) lattice points on each integer max-norm shell and summing \(26/j^2\). For the trap constant L of §1, \(L^3=4S_1(4+4\beta)^2\), so \(n_0=10^{-80}\) works in (2). Both residuals \(\omega,\zeta\) vanish. Hence \(n_1=v=f=w=w_P=\theta=w'=y=0\), \(g^*=3/4,\kappa_2=1/2,\kappa_3=1/4\), with finite \(j=1/4+b_0\) and any fixed positive \(\alpha\). Theorems 1–3 apply and \(P^*=P\).

**Packet.** Now L denotes the odd side length. Every \(K+2\pi a/L\) in the stated index box is already in the chosen primitive zone, even at the lower face. The \(L^3\) unnormalised exponentials each have squared norm \(L^3\), giving \(\|\psi\|_2=1\). The \(mL^3\) indices \(a+10Lj e_1\) are distinct, disjoint from the occupied box and all at level 2. Their coefficients \(L^{-3}/\sqrt m\) give \(\|\psi S\|_2=1\). S alone has unit mean square, hence squared norm \(L^3\) on the supercell. Removing \(|\psi\rangle\langle\psi|\) and adding \(|\psi S\rangle\langle\psi S|\) gives a measurable rank-\(L^3\) projector with kinetic energy bounded uniformly in K for each fixed L. Thus \(n=1\), squared HS distance 2, linear energy \(2(2-0)=4\), and \(\delta=2|\psi|^2(|S|^2-1)\).

**Hartree.** In mean Fourier coefficients the nonzero values at \(2\pi(10he_1+a/L)\) are
\[
 \widehat\delta=2L^{-3}(1-|h|/m)\prod_i(1-|a_i|/L),\qquad
 0<|h|<m,\quad |a_i|<L .
\]
The clusters are disjoint, contain fewer than \(8L^3\) points each, and have \(|G|\ge18\pi|h|\). Thus
\[
 \tfrac12D=2\pi L^3\sum_{G\ne0}|\widehat\delta_G|^2/|G|^2
 \le\frac{16}{81\pi}\sum_{h\ne0}h^{-2}=16\pi/243\in(0.206853837273,0.206853837274)
\]
where the interval encloses the upper bound.

**Exchange.** The density divided by two is \(F=1-|\psi|^2+|\psi|^2|S|^2\). On \(|x_1|\le1/(20m),\ |x_2|,|x_3|\le1/2\) the three Dirichlet ratios \(|\sin(\pi x_i)/(L\sin(\pi x_i/L))|\) are at least \(2/\pi\), with limits at zero. The ratio \(|\sin(10\pi m x_1)/(\sqrt m\sin(10\pi x_1))|\) is at least \(2\sqrt m/\pi\). Since \(|\psi|\le1\), \(F\ge (2/\pi)^8m>2.69\cdot10^{13}\). Convexity gives nonnegative loss everywhere and \(4F/3\le F^{4/3}/2\) on this box of volume \(1/(10m)\). The loss is at least
\[
 \frac{c2^{4/3}}{20m}[(2/\pi)^8 m]^{4/3}
 =\left(\frac{81\,2^{32}m}{32000\pi^{33}}\right)^{1/3}
 \in(75.297929486087,75.297929486089).
\]
Thus \(\Delta E<-71.09107564\) per supercell. The per-primitive pair count and squared HS distance are \(L^{-3}\) and \(2L^{-3}\). This sequence rules out a common positive radius in those per-primitive units under the hypotheses alone. It does not give a fixed negative energy gain per primitive cell, contradict (5), or settle realistic potentials. “For every L” in line 135 refers to the odd L introduced in line 126. Odd sizes suffice. The literal symmetric index box would have only \((L-1)^3\) terms for even L.

For the numerical intervals I used rational arithmetic with \(3.141592653589793<\pi<3.141592653589794\), checked by alternating sums for \(16\arctan(1/5)-4\arctan(1/239)\) with 14/15 and 4/5 terms respectively. Cube roots were bounded by cubing rational endpoints, using \(b_0^3=16/(9\pi)\).

## 4. Density and non-polynomial terms

### Exact identities versus exact data

**Lines 161 and 163.** “With S = 1+F let ρ̃ be the density of U(1−F)U\*, a trigonometric polynomial with exact coefficients.” “ρ itself is not known exactly.” “Known exactly is d̃ = p³−ρ̃.”

The finite spatial support follows from (H1). Computability of the zone averages as exact numbers needs extra input. For example let \(U=\sqrt{1+\delta 1_A(k)}\,e_0\) on the unit cube, with \(0<\delta<1\) and A an arbitrary measurable set. Then \(P=|e_0\rangle\langle e_0|\), \(\rho=2\) exactly, and \(\tilde\rho=2(1-\delta^2\fint1_A)\). No finite mesh determines the latter for arbitrary A. **Repair.** State that exact coefficients are available for exact polynomial U and p data with exact zone moments, or assume certified coefficient enclosures and propagate their uncertainty. The true density is generally unknown. In the intended polynomial setting this qualification costs no new analytic term.

### Density and the two scalar bounds

Let \(W=US^{-1/2}\), \(\tilde P=U(I-F)U^*\). Since F commutes with S,
\[
 P-\tilde P=WF^2W^*,\qquad 0\le P-\tilde P\le\varepsilon^2P .
\]
Evaluating the finite-wave diagonal and taking twice the mean gives \(0\le f:=\rho-\tilde\rho\le\varepsilon^2\rho\), hence \(\rho\le\tilde\rho/(1-\varepsilon^2)\). Tracing gives \(\int f=2\fint\|F\|_{HS}^2\). The relative bound can be attained for a scalar constant Gram defect. Also \(d=\tilde d-f\), so \(|d|\le B:=|\tilde d|+\varepsilon^2\rho\).

Write \(u=\rho^{1/3}\). Then \(|p-u|=|d|/(p^2+pu+u^2)\le |d|/p^2\). With \(z=u/p\), the tangent remainder is
\[
 A=\rho^{4/3}-p^4-(4/3)p(\rho-p^3)
 =\tfrac13p^4(z-1)^2(3z^2+2z+1).
\]
The difference \((z^2+z+1)^2-(3z^2+2z+1)=z^4+2z^3\ge0\) proves \(0\le A\le d^2/(3p^2)\), including equality at \(z=0\). The quotient in line 167 extends at \(\tau=1\) with value \(2/9\). Its derivative with respect to \(z=\tau^{1/3}\) is \(-2z^2(z+1)/(z^2+z+1)^3\).

### Error budgets

**Residual, line 169.** Put \(\|v\|_\rho^2=\frac12\int\rho|v|^2\). The signed difference is \(X=V_H[f]-(4/3)c(u-p)\). Since \(\|\rho\|_2\le R^{3/2}\sqrt{2N}\),
\[
 \|V_H[f]\|_\rho\le R^{3/2}\|V_H[f]\|_2/\sqrt2
 \le (4\pi/g^2)\sqrt N R^3\varepsilon^2.
\]
The exchange contribution is at most
\[
 (4/3)c\left[(\tfrac12\int\rho\tilde d^2/p^4)^{1/2}
 +\varepsilon^2(\tfrac12\int\rho^3/p^4)^{1/2}\right].
\]
Adding these accounts for the cross term by the triangle inequality. The unknown densities in positive upper bounds can be replaced by \(\tilde\rho/(1-\varepsilon^2)\), and denominators by powers of \(p_{\min}\) if needed.

**Operator, line 170.** With the same \(\nu\), \(J-J_p=V_H[f]-(20/9)c(u-p)\) since \(4/3+8/9=20/9\). The H difference uses only \(4/3\). Cauchy–Schwarz on nonzero mean Fourier coefficients gives
\[
 \|V_H[f]\|_\infty\le4\pi(S_0/\Omega)^{1/2}\|f\|_2
 \le4\pi(S_0/\Omega)^{1/2}\varepsilon^2R^{3/2}\sqrt{2N}.
\]
Thus adding \((20/9)c\max B/p_{\min}^2\) covers all three true forms with P and Q fixed. Subtract the error from lower margins and increase \(\beta\). If V is also approximated add \(\sup\|Y_k\|\). This estimate does not justify substituting \(\tilde P\) for an orthogonal projector in the form tests.

**Energy, line 171.** The displayed exchange estimate is correct. The integrand difference is \(A+(4/3)pf\), so its integral lies between zero and
\[
 \int B^2/(3p^2)+(8/3)\max p\,\fint\|F\|_{HS}^2 .
\]
The **signed** error in the energy (true minus tangent approximation) is in \([-c\,\text{upper bound},0]\). Both the sign and the factor of two in the charge defect matter.

**Scope of the last sentence.** “The Hartree energy and the other terms linear in ρ have their own error from ρ−ρ̃.” This is true for terms of the indicated kind. It is incomplete as a recipe for enclosing \(E(P)\) if the one-body trace is also evaluated with \(\tilde P\). The missing distinction is between a density and a density matrix. For example, take \(U=\sqrt{1+\varepsilon}\,e_G\) on the centred unit cube. All G give the same \(\rho=2,\tilde\rho=2(1-\varepsilon^2)\), but the spin-included kinetic error is \(\varepsilon^2(|G|^2+\pi^2)\). Such P can satisfy (1) by prescribing level zero on G and \(T+2\) on its complement, with a finite G-dependent \(\beta\). A nonlocal V likewise needs matrix elements.

**Minimal completion if computing the whole energy.** Enclose the one-body trace independently, or use the following estimates with \(\Pi\) the (H1) wave cutoff:
\[
 \begin{aligned}
 \tfrac12[D(\rho,\rho)-D(\tilde\rho,\tilde\rho)]
 &=D(\tilde\rho,f)+\tfrac12D(f,f),\\
 |\tfrac12D(\rho+\tilde\rho,f)|
 &\le(4\pi/g^2)\|\rho\|_2\|f\|_2,\\
 |2\fint\operatorname{Tr}(T+V)(P-\tilde P)|
 &\le 2\sup_k\|\Pi(T_k+V_k)\Pi\|\,\fint\|F\|_{HS}^2 .
 \end{aligned}
\]
The Hartree cross term need not be positive since the zero mode is omitted. For a bounded local multiplier the error is at most \(\|V\|_\infty\int f\). If the trace uses \(V_{\rm pol}\), splitting off Y on the true P costs at most another \(2N\sup\|Y_k\|\). These terms are separate from the displayed exchange inequality.

### LB weights, line 173

I found no fault under the stated interpretation of enlarging the weights. Let \(w=\rho^{-2/3}\). If \(p^3\le\rho\) then \(p^{-2}\ge w\). If \(|d|\le qp^3\) then \(\rho\ge(1-q)p^3\) and \((1-q)^{-2/3}p^{-2}\ge w\). For either majorant \(w'\), set \(U'_{ik}=(w'/w)U_{ik}\) in the weight construction of LB line 207. The **true** left side of (7b) is multiplied by \(w/w'\le1\), and (7a) becomes harder. Keep the boundedness and positivity requirements. Replacing w only in the numerator of (7b) at fixed U would instead increase that test, for example by \(2^{2/3}\) at \(\rho=2,p=1\). The unscaled construction in LB gives \(F_0=1\), so an actual strict \(F_0<1\) still has to be demonstrated.

## Attempts to break the estimates

The following were failed searches for counterexamples, separate from the proofs. I used Python rational arithmetic, comparing sums of square roots by sign checks and squaring.

- 1,500 real three-dimensional compression tests (seed 106), with rank-one frames of varying norm, diagonal D spanning \(10^{-6}\) to \(10^5\), a positive rank-one perturbation of \(\max(I,D)\), arbitrary scalar shifts and a split remainder. I inverted the two-dimensional restricted form in an orthogonal basis and checked both the inverse comparison and the norm sum.
- 5,000 Gram and tangent tests (continuing seed 106) with two Gram eigenvalue defects in \([-0.99,0.99]\), ratios near equality, zero density and widely separated p and cube root. Another 1,000 four-point Fourier tests (seed 7) used nonnegative multipliers \(0,1,1/3,1/2\) in units with the Coulomb prefactor one. These tested the norm estimates for the residual and operator in a finite analogue.
- 4,000 pairs of loss tests (seed 5) with \(s\le1\) at the smallest admissible \(\sqrt b=|s-\sqrt{1-a}|\), and \(s=1+\sqrt b\) on the upper side. I also varied e over powers from \(10^{-12}\) to \(10^{12}\). In 1,000 fractional rotation tests (seed 9) across 2 to 12 blocks I checked the diagonal and coherence bounds and separately the cubed kinetic prefactor.
- For all 24 combinations of \(L=1,3,5,7,9,11\) and \(m=1,2,3,7\), exact frequency counts checked orthogonality and the first-coordinate autocorrelation after subtraction. The other coordinates have the ordinary triangular multiplicities. The large-m conclusion uses the analytic bounds above.

## Scope and remaining uncertainty

I took LB Theorem 2 as allowed, checked its constants where transferred, and did not re-referee the older existence and uniqueness proofs, independently certify the helium or argon computations, or check material referenced outside the two supplied files.

The two places where I am least sure concern scope. First, the zone and quadrature implementation are unspecified, so I can certify the polynomial rule under the conditions above but cannot identify the order or subdivision actually used. Second, the text does not say whether the one-body trace is evaluated separately or with the approximate density matrix. The extra trace bound is needed in the latter case. Neither uncertainty changes the supercell verdicts.
