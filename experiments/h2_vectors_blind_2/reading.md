| $R$ | $s$ | $\langle u,u\rangle$ | $E_s$ | $\tau$ | $g$ | $o$ | $L$ | Trusted significant digits |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 11/20 | 0.15257182652147424 | -1.1423267662803948 | 0.000010200438451200727 | -0.79608488371293829 | -0.69555063936049186 | -1.1453240529222348 | 15 |
| 5 | 7/25 | 0.0082752640922965678 | -1.1612430747241373 | 0.000043256350364486116 | -0.72442029516760771 | -0.67729161322828175 | -1.1633762951048983 | 15 |
| 6 | 7/50 | 0.00020898621820285395 | -1.1522097686130362 | 0.00022463680105242150 | -0.67863571513331894 | -0.65731055903505285 | -1.1635443035491358 | 15 |
| 2 | 1 | 9.7865201494379766 | -1.1381325700422917 | 0.0000065341701945829703 | -1.1026342144949465 | -0.66753439220238293 | -1.1382434750245351 | 15 |
| 1.6 | 1 | 11.520113167951194 | -1.1685830685418391 | 0.0000057660209418060467 | -1.2159372245053716 | -0.63361728920575892 | -1.1686362299861181 | 15 |
| 1.35 | 1 | 9.8052466173226270 | -1.1739634289306869 | 0.0000057485343420064258 | -1.3028045902622797 | -0.60633932624609857 | -1.1740046683555328 | 15 |
| 1.3 | 1 | 9.4627194629539251 | -1.1723468361018247 | 0.0000060295297714105852 | -1.3219713911112564 | -0.60049607537671472 | -1.1723882704757220 | 15 |
| 1.2 | 1 | 8.7826605289819099 | -1.1649348834088387 | 0.0000069191253545378536 | -1.3623078578336629 | -0.58860268543890924 | -1.1649787642558828 | 15 |
| 0.9 | 1 | 6.7333833947485469 | -1.0836425180153748 | 0.000014098228953545376 | -1.5013815992357867 | -0.55343515437575676 | -1.0837155194291179 | 15 |

**Numerical estimates, in bohr and hartree.** I trust 15 significant digits for each computed quantity in the first table, with two extra digits displayed for comparison. These are empirical accuracy judgments. The inputs $R,s$ are exact. I read the parity in item 3 as inversion through the midpoint, and $g,o$ as electronic energies without nuclear repulsion. I ignored the `h2plus` trial functions. I used both copies of each symmetrized term, also when identical. The norm is the full six-dimensional integral with the specified coefficients.

### Gap check and evaluation of $L$

All nine pass $0<\alpha<v$. The smallest margin $v-\alpha=\rho-E_s$ occurs at $R=4$. The last column checks the branch using $\delta=g-1/2-2o$, positive when $2o$ wins. I used the values before rounding for display in
$$
 e_0=2g+1/R,\quad \rho=1/R+\min(g-1/2,2o),\quad
 \alpha=E_s-e_0,\quad v=\rho-e_0,\quad
 L=e_0+\frac{\alpha^2(v-\alpha)}{\alpha(v-\alpha)+v\tau/s}.
$$

| $R$ | Minimum | $e_0$ | $\rho$ | $\alpha$ | $v$ | $v-\alpha$ | $\delta$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | $2o$ | -1.342169767426 | -1.141101278721 | 0.199843001145 | 0.201068488705 | 0.001225487559 | 0.095016395008 |
| 5 | $2o$ | -1.248840590335 | -1.154583226457 | 0.087597515611 | 0.094257363879 | 0.006659848268 | 0.130162931289 |
| 6 | $2o$ | -1.190604763600 | -1.147954451403 | 0.038394994987 | 0.042650312197 | 0.004255317210 | 0.135985402937 |
| 2 | $g-1/2$ | -1.705268428990 | -1.102634214495 | 0.567135858948 | 0.602634214495 | 0.035498355547 | -0.267565430090 |
| 1.6 | $g-1/2$ | -1.806874449011 | -1.090937224505 | 0.638291380469 | 0.715937224505 | 0.077645844036 | -0.448702646094 |
| 1.35 | $g-1/2$ | -1.864868439784 | -1.062063849522 | 0.690905010853 | 0.802804590262 | 0.111899579409 | -0.590125937770 |
| 1.3 | $g-1/2$ | -1.874712012992 | -1.052740621880 | 0.702365176890 | 0.821971391111 | 0.119606214221 | -0.620979240358 |
| 1.2 | $g-1/2$ | -1.891282382334 | -1.028974524500 | 0.726347498925 | 0.862307857834 | 0.135960358909 | -0.685102486956 |
| 0.9 | $g-1/2$ | -1.891652087360 | -0.890270488125 | 0.808009569345 | 1.001381599236 | 0.193372029891 | -0.894511290484 |

## Applying the Hamiltonian

Write $f=R/2$, $b=2a$, $(x,y,X,Y)=(x_1,y_1,x_2,y_2)$, $D=x^2-y^2$, $G=X^2-Y^2$, $r=r_{12}$, and $w=\exp[-a(x+X)]$. Put A at $z=-f$. The distances for electron 1 are $f(x+y), f(x-y)$, the axial coordinate is $fxy$, and the cylindrical radius is $f\sqrt{(x^2-1)(1-y^2)}$. Each electron contributes $f^3D\,dx\,dy\,d\phi_1$ or its counterpart to the volume. Here $x,X\ge1$, $-1\le y,Y\le1$.

Treat $r$ as a separate argument of the polynomial. Let $d_x=\partial_x-a$ and $d_y=\partial_y$ hold the other arguments fixed. At fixed $r$ the Laplacian acting on $wU$ for electron 1 gives $w/(f^2D)$ times
$$
 \mathcal D U=d_x[(x^2-1)d_xU]+d_y[(1-y^2)d_yU].
$$
This follows from the orthogonal scale factors $f\sqrt{D/(x^2-1)}, f\sqrt{D/(1-y^2)}$ and the cylindrical radius. There is no explicit azimuth dependence left at fixed $r$.

For $\mathbf d=\mathbf r_1-\mathbf r_2$,
$2r_{1A}\nabla_1 r_{1A}\cdot\mathbf d=r^2+r_{1A}^2-r_{2A}^2$, and likewise for B. Thus
$$
 Z_\pm=\frac{x\mp y}{4}\left[\frac{r^2}{f^2}+(x\pm y)^2-(X\pm Y)^2\right],
 \qquad
 D\nabla_1 x\cdot\mathbf d=Z_++Z_-,\quad
 D\nabla_1 y\cdot\mathbf d=Z_+-Z_- .
$$
Since $\nabla_1 r=\mathbf d/r$, $\nabla_2 r=-\mathbf d/r$, $|\nabla_i r|^2=1$ and $\Delta_i r=2/r$, the chain rule yields
$$
\begin{aligned}
 H_s u &= \frac{w}{r}V,\qquad V=S+F/D+J/G,\\
 S&=(s+r/R)U-r U_{rr}-2 U_r,\\
 F&=-r\left[\frac{\mathcal D U}{2f^2}+\frac{2x}{f}U\right]
 -(Z_++Z_-)d_x U_r-(Z_+-Z_-)d_y U_r,\\
 J&= F(X,Y,x,y,r).
\end{aligned}
$$
Here $J$ uses exchange symmetry. At ordinary electron coalescence $Z_\pm$ vanish and the $1/r$ coefficient in $H_s u/w$ is $sU|_{r=0}-2U_r|_{r=0}$ evaluated on the diagonal. I retained this term for every $s$. The distance functions have locally integrable Laplacians, with no point masses since their first derivatives are bounded. No differentiation of a Coulomb potential is involved. Near simultaneous coalescences the original Cartesian chain rule bounds $|H_su|$ locally by a constant times $1+1/r+\sum_{i=1}^2\sum_{C=A,B}1/r_{iC}$, where the sum runs over both electrons and both nuclei. Indeed gradients of all distances are bounded, and only the Laplacians and potentials introduce inverse distances. Each inverse distance is locally square integrable in the corresponding three relative coordinates. This also explains why no small balls need to be excised.

## Six-dimensional integrals

Define $I$ to integrate over $x,y,X,Y$ with weight $e(x)e(X)$, $e(t)=\exp[-b(t-1)]$, and **average** over the relative azimuth. The common factor is $\mathcal V=(2\pi)^2 f^6\exp(-2b)$. Exchange symmetry lets me use the following integrands inside $I$ (equalities of integrals suffice).
$$
\begin{aligned}
 N&=DG U^2,\qquad B=U(DG S+2G F),\\
 W&=DG S^2+4G SF+2FJ+2G F^2/D,\\
 \langle u,u\rangle&=\mathcal V I(N),\qquad E_s=I(B/r)/I(N),\\
 \tau&=\frac{I(W/r)-2E_s I(B)+E_s^2 I(rN)}{I(N)}.
\end{aligned}
$$
In $DG V^2$ the cross term $2FJ$ loses both denominators. Each square retains only one nuclear denominator and the two integrals coincide. The weight $r$ in $\tau$ leaves at worst $1/r$ in the relative distance. No $s$ multiplies the weight. All polynomial construction and reduction to moment coefficients below use exact rational arithmetic.

### Relative azimuth and the finite projection

Put $T(t)=t^2-1$, $M=\sqrt{T(x)T(X)(1-y^2)(1-Y^2)}$. Then
$$
 r^2=f^2[x^2+y^2+X^2+Y^2-2-2xyXY-2M\cos\phi].
$$
Write each power as $(r^2)^n r^\epsilon$ with $\epsilon=0$ or $-1$. Expand the polynomial part as $\sum_{m\in\mathbb Z} M^{|m|} C_{|m|} \exp(im\phi)$. This convention takes out the square roots. Multiplication by $r^2$ mixes adjacent modes, as implemented by Horner's rule in the appendix. For $\epsilon=0$ only $C_0$ survives.

For $\epsilon=-1$ use the prolate Neumann expansion. In the following $P_l^{(m)},Q_l^{(m)}$ mean ordinary derivatives of the Legendre functions, with $Q_0(t)=h(t)=\tfrac12\log[(t+1)/(t-1)]$ for $t>1$. Define
$$
 A(t)=T(t)^m P_l^{(m)}(t),\quad
 A(t)h(t)-B_l(t)=T(t)^m Q_l^{(m)}(t),\quad
 H(t)=(1-t^2)^m P_l^{(m)}(t).
$$
$A,B_l,H$ depend on both $l,m$. $B_l$ is polynomial by the Legendre recurrence and $h'=-1/T$. With $x_{\min}=\min(x,X)$ and $x_{\max}=\max(x,X)$, the averaged contribution of $C_m$ for $m\ge0$ is the sum over $l\ge m$ of
$$
 C_m\frac{(2-\delta_{m0})(-1)^m(2l+1)}{f}
 \left[\frac{(l-m)!}{(l+m)!}\right]^2
 H(y)H(Y) A(x_{\min})\,[A(x_{\max})h(x_{\max})-B_l(x_{\max})].
$$
For the normalization, separate the Green equation $-\Delta(1/r)=4\pi\delta$ into Fourier modes and associated Legendre functions. The angular square norm is $2(l+m)!/[(2l+1)(l-m)!]$. The regular and decaying radial factors before multiplying by $M^m$ are $T^{m/2}$ times the respective derivatives of $P_l,Q_l$. Their Wronskian multiplied by $T$ is $(-1)^{m+1}(l+m)!/(l-m)!$. The radial derivative jump, angular norm and pairing of the two Fourier signs give the prefactor above. The extra $M^m$ completes the integer powers in $A,H$.

The $Y$ dependence of $C_m$ is polynomial even for the nuclear term $1/D$. Integration of $Y^k H(Y)$ vanishes for $k<l-m$ by associated Legendre orthogonality (or integration by parts) and for wrong parity. Thus the projection is finite, with $l\le m+\deg_Y C_m$. It can be performed for unequal radial arguments before integration across $x=X$. The Coulomb singularity is locally integrable. There is no angular tail to estimate.

The regular angular moments just use $\int_{-1}^1 y^{2j}\,dy=2/(2j+1)$. For $1/D$ divide out the polynomial part in $y$, leaving degree at most one in the numerator before multiplying by $H(y)$. For an even polynomial $P$, use
$$
 \int_{-1}^1 \frac{P(y)}{t^2-y^2}\,dy
 =\frac{2h(t)}{t}P(t)+\int_{-1}^1\frac{P(y)-P(t)}{t^2-y^2}\,dy .
$$
The last integrand is polynomial and the odd part integrates to zero. This handles the nuclear singularity explicitly.

### Ordered radial integration

Set $t=x$, $q=X$. The angular result, leaving the Neumann radial factors separate, is a sum of $q^j [p_0(t)+h(t)p_1(t)]/t$. For a polynomial $P$ let $\mathcal C(P)$ be the polynomial satisfying $b\mathcal C-\mathcal C'=P$, so $\int_t^\infty e(q)P(q)\,dq=e(t)\mathcal C(P)(t)$. For an even distance power, $q^j$ simply contributes $\mathcal C(q^j)(1)$.

For the Coulomb kernel let
$$
 C=\mathcal C(q^j A),\quad K=\mathcal C\big(q^j B_l+\operatorname{quot}(C,T)\big),\quad
 I_-(t)=E_1(b(t-1)),\qquad I_+(t)=e^{2b}E_1(b(t+1)),
$$
where $E_1(z)=\int_z^\infty e^{-v}\,dv/v$. Integrating the radial kernel against $q^j e(q)$ gives
$$
 C(1)(A h-B_l)+e(t)(B_l C-A K)
 +\tfrac12 A[C(-1) I_+-C(1) I_-],
$$
with unmarked polynomials evaluated at $t$. Indeed $q<t$ gives $(A h-B_l)[C(1)-e(t)C(t)]$. Above $t$, integration by parts on the term with $h(q)$ introduces $-C/T$, whose proper fraction is $-C(1)/(2(q-1))+C(-1)/(2(q+1))$. The boundary terms proportional to $e(t)C(t)A(t)h(t)$ cancel.

This leaves moments of $t^{i-1}e(t)$ times
$$
 1,\ h,\ h^2,\ e,\ e h,\ I_-,\ I_-h,\ I_+,\ I_+h ,
$$
with $i$ starting at zero. I used the trapezoidal rule in $z$ with $u'=t-1=\exp(z-\exp(-z))$ and $dt/dz=u'(1+\exp(-z))$. Both ends decay rapidly even for the logarithm squared. The logarithm and $E_1$ evaluations use $u'$ directly. The code uses Arb for this quadrature and the final sums.

## The one-electron levels

Let $p=f\sqrt{-2E}$ for a negative electronic energy. Multiplying the one-electron equation by $2 f^2 D$ gives a zero eigenvalue of the sum of two operators. For azimuthal quantum number $m$ these are
$$
 \begin{aligned}
 A_x &= -\partial_x (x^2-1)\partial_x -2R x +p^2 x^2 +m^2/(x^2-1),\\
 A_y &= -\partial_y (1-y^2)\partial_y -p^2 y^2 +m^2/(1-y^2).
 \end{aligned}
$$
Take regular boundary conditions and decay as $x\to\infty$. At fixed parity it suffices to use the lowest eigenvalue of each operator at $m=0$. To see why, inversion sends $y\to-y$ and adds $\pi$ to the azimuth. In a normalized associated Legendre basis the allowed $l$ have the given inversion parity, $l\ge |m|$. Multiplication by $y$ couples $l$ to $l+1$ with
$c_l(m)=\sqrt{((l+1)^2-m^2)/[(2l+1)(2l+3)]}$ and similarly downwards, with missing links zero. Thus $y^2$ has nonnegative entries bounded by their $m=0$ values. The angular kinetic diagonal $l(l+1)$ is unchanged. Taking absolute coefficients and embedding them at $m=0$ can only lower the angular form. The radial centrifugal term also favors $m=0$. The lowest sum increases with $p^2$ since the multiplier is $x^2-y^2>0$ almost everywhere. Its zero gives the lowest energy of that parity.

For $m=0$ put $c_l=c_l(0)$ with $c_{-1}=0$. The angular diagonal and link to $l+2$ are $l(l+1)-p^2(c_l^2+c_{l-1}^2)$ and $-p^2c_lc_{l+1}$. For the radial problem use $\exp(-t/2)L_n(t)$ for $t=2p(x-1)$ with ordinary Laguerre polynomials, $n=0,1,\ldots$. The differentiated polynomial part of $A_x$ after removing the exponential acts on $L_n$ as
$$
 [n(t+4p)+(1-R/p)t+2p+p^2-2R]L_n-t L_n'.
$$
Using $t L_n'=n(L_n-L_{n-1})$ and the three-term recurrence, the diagonal and link to $n+1$ are
$$
 (2n+1)(n+1-R/p)+4pn-n+2p+p^2-2R,\qquad -(n+1)(n+1-R/p).
$$

I seeded $p,\lambda$ with double precision tridiagonal eigensolves and scalar root finding, then used high-precision Newton steps for simultaneous zero eigenvalues of $A_x+\lambda$ and $A_y-\lambda$. Backward elimination gives the last remaining pivot as a scalar function of both variables. For diagonal $d_i$ and link $b_i$ from row $i$ to $i+1$, form $t_i=d_i-b_i^2/t_{i+1}$ starting with the bottom diagonal. I differentiated this recurrence and checked that all pivots except $t_0$ stayed positive. This also distinguishes the lowest eigenvalue in each truncated matrix at a zero. The code checks that the sum of the two absolute final pivot residuals is below $10^{-45}$. It reports $-2p^2/R^2$.

## Checks and accuracy

### Main quadrature, precision and cancellation

The grid is $z=k/J$, $-CJ\le k\le CJ$. These are maximum absolute changes over the nine files compared using the printed high-precision results, rounded here to about three significant digits. “Same” means equal in the saved strings (at least 105 significant digits in the final 512-bit runs). I varied one control at a time.

| Change | Other controls | Norm | $E_s$ | $\tau$ |
|---|---|---:|---:|---:|
| $J=8\to16$ | 384 bits, $C=5$ | 5.96e-24 | 5.73e-23 | 1.45e-22 |
| $J=16\to32$ | 384 bits, $C=5$ | 6.24e-54 | 6.89e-53 | 3.34e-53 |
| $C=5\to6$ | 384 bits, $J=32$ | 6.91e-68 | 1.67e-69 | 6.72e-69 |
| 256 to 384 bits | $J=32,C=6$ | 3.31e-73 | 4.85e-73 | 6.25e-34 |
| 384 to 512 bits | $J=32,C=6$ | <1e-100 | <1e-100 | 1.93e-72 |
| $J=32\to52$ | 512 bits, $C=6$ | Same | Same | Same |
| $C=6\to7$ | 512 bits, $J=52$ | Same | Same | Same |

For a measure of cancellation I summed absolute values of the products of the final rational coefficients and their individual moments for $I(W/r)$ and divided by $I(N)\tau$. This ratio ranges from $1.39\times10^{28}$ at $R=6$ to $2.83\times10^{46}$ at $R=0.9$. Thus even after exact collection I would not use binary64 for this representation. Arb's minimum relative accuracy for the **discrete** $\tau$ sums was 91 bits at 256-bit working precision and 346 bits in the final run. The corresponding final minima for norm before volume scaling and energy were 496 and 495 bits. These diagnostics cover arithmetic on a given grid. The grid changes above test discretization separately.

### One-electron convergence

$N_x,N_y$ count Laguerre functions and Legendre functions of the chosen parity. Each row gives the maximum absolute change across all nine $R$. The initial settings were 224 bits, five Newton steps and 48 functions per matrix for the double precision seed.

| Change | Held fixed or carried forward | $g$ | $o$ |
|---|---|---:|---:|
| $N_x=32\to64$ | $N_y=12$ | 1.89e-17 | 6.92e-16 |
| $N_x=64\to128$ | $N_y=12$ | 1.22e-24 | 1.39e-21 |
| $N_y=12\to24$ | $N_x=128$ | 1.07e-37 | 3.30e-40 |
| $N_x=128\to256$ | $N_y=24$ | 8.34e-35 | 1.43e-29 |
| $N_x=256\to512$ | $N_y=24$ | 3.49e-49 | 8.07e-41 |
| $N_y=24\to40$ | $N_x=512$ | <1e-58 | <1e-58 |
| 224 to 320 bits | $512,40$ | <1e-58 | <1e-58 |
| 5 to 7 steps | $512,40$, 320 bits | <1e-58 | <1e-58 |
| Seed sizes 48 to 64 | same, 7 steps | <1e-58 | <1e-58 |

The last four changes gave identical 60-significant-digit strings. Using even the coarsest tested main grid (384 bits, $J=8,C=5$) and smallest matrices $(32,12)$ together, the largest change in $L$ from final was $8.49\times10^{-21}$. On the six rows where $g-1/2$ wins, $L$ is independent of $o$ as long as the branch stays fixed.

**Errors caught and corrected.** My first floating-point angular seed evaluated a square root at the nonexistent link below $l=0$. A NaN stopped the solver. I set that link to zero. More importantly, I initially propagated the squared coupling to the row below when passing the eliminated pivot back to the row above, in both tridiagonal systems. A negative pivot in the $R=1.6$ odd calculation exposed this. I changed the update at row $i$ to pass $b_{i-1}^2/t_i$ and redid all levels and derived results. A separate type error in the float cross-check came from using FLINT integer exponents with NumPy arrays. I converted them to Python integers.

### Second route at $R=5$

I reused the polynomial differential operator but integrated the azimuth directly using complete elliptic integrals. In particular this calculation uses neither the Neumann expansion nor its radial moments. Let $d_1,d_2$ be the cylindrical radii and $z_1,z_2$ the axial positions. Put $a_\pm=(d_1\pm d_2)^2+(z_1-z_2)^2$, $A=(a_++a_-)/2$ and $m=1-a_-/a_+$. With $M_k$ the azimuthal average of $r^k$, the substitution $\phi/2$ gives
$$
 M_{-1}=\frac{2K(m)}{\pi\sqrt{a_+}},\quad M_1=\frac{2\sqrt{a_+}}{\pi}\operatorname E(m),\quad M_0=1,\quad M_2=A .
$$
The elliptic argument is the parameter (squared modulus). I evaluated $K$ via its complementary parameter $a_-/a_+$ to retain the logarithmic singularity. Integrating the derivative of $\sin\phi\,r^k$ over a period gives
$$
 (k+2)M_{k+2}=2(k+1)A M_k-k\,a_-a_+M_{k-2}.
$$
Only powers through 5 are needed for this file. I formed $V$ directly with both denominators and averaged products of the polynomials by these $M_k$. For conditioning I subtracted a reference energy $-1.16$ first. With $W'=V-E_{\rm ref}rU$ and $\delta=E_s-E_{\rm ref}$ computed in the same quadrature, the residual integrand including the Jacobian is $DG[(W')^2/r-2\delta U W'+\delta^2 r U^2]$ times the exponential.

I used tensor Gauss–Legendre on the unit four-cube in binary64. Exchange and simultaneous inversion allow restriction to $x\ge X$, $y\le Y$ with factor four. For nodes $t,u,v,w$ define
$$
 \Phi(v)=v^4(35-84v+70v^2-20v^3),\quad
 x-1=B t^4,\quad X-1=(x-1)(1-u^2)^4,\quad
 y=2\Phi(v)-1,\quad Y=y+(1-y)\Phi(w).
$$
This clusters nodes near the nuclear corners and the diagonal. I evaluated $1-y^2,1-Y^2$ in factored form using $1-\Phi(v)=\Phi(1-v)$. An earlier change of variables ($x-1=Bt^2$, $X-1=(x-1)(1-u^2)$ and $\Phi(v)=v^2(3-2v)$) converged too slowly in $\tau$, still low by $2.38\times10^{-8}$ at 64 nodes per direction and $B=10$. That motivated the fourth powers. The code and table use the fourth powers.

| Nodes per variable | $B$ | Norm | $E_s$ | $\tau$ |
|---:|---:|---:|---:|---:|
| 16 | 10 | 0.008275294576460169 | -1.16124265656119 | 4.244495040344631e-05 |
| 24 | 10 | 0.008275263618496835 | -1.16124307223041 | 4.325639273963136e-05 |
| 32 | 10 | 0.008275264092024852 | -1.161243074723184 | 4.325632845981885e-05 |
| 40 | 10 | 0.00827526409229663 | -1.16124307472414 | 4.325635013118086e-05 |
| 48 | 10 | 0.008275264092296472 | -1.161243074724133 | 4.325635029362544e-05 |
| 56 | 10 | 0.008275264092296473 | -1.161243074724136 | 4.325635034323517e-05 |
| 64 | 10 | 0.008275264092296489 | -1.161243074724137 | 4.325635035705014e-05 |
| 64 | 8 | 0.008275264092296479 | -1.161243074724137 | 4.325635035271953e-05 |
| 64 | 12 | 0.008275264092296484 | -1.161243074724137 | 4.325635035707859e-05 |

At 64 nodes and $B=10$ the absolute discrepancy in $\tau$ is about $7.44\times10^{-15}$ (relative $1.72\times10^{-10}$). All three 64-point energy discrepancies are below $10^{-14}$. Allowing for observed variation I count **13 significant digits in energy and 9 in the residual** as confirmed by this route. Higher confidence in the main table uses the high-precision convergence tests.

### Cartesian finite differences

For each $R$ I reset the same random seed and drew four points, with each Cartesian component drawn uniformly from the multiples of $0.001$ bohr between $-2.5$ and $2.5$ bohr inclusive. The table gives the six components in units of $0.001$ bohr, grouped by electron in Cartesian order. I evaluated $u$ straight from the JSON terms and Cartesian distances. For each of the six coordinates I used $(u(P+h e_i)-2u(P)+u(P-h e_i))/h^2$, summed these, multiplied by $-1/2$ and added the full potential times $u(P)$. I compared this with $w V/r$ evaluated from the analytic polynomials. The columns after $H_su$ are absolute discrepancies. The 320-bit and 448-bit runs agreed at the displayed precision.

| $R$ | Point times 1000 | $H_su$ | $h=10^{-5}$ | $10^{-10}$ | $10^{-15}$ | $10^{-20}$ |
|---:|---|---:|---:|---:|---:|---:|
| 4 | 665, 652, -1138, 1255, 1284, -1677 | -0.001926554910872103101 | 3.649e-14 | 3.649e-24 | 3.649e-34 | 3.649e-44 |
| 4 | -2337, -737, 2, 640, 309, -175 | -0.001511379577290103591 | 3.254e-15 | 3.254e-25 | 3.254e-35 | 3.254e-45 |
| 4 | -1533, -2114, -1127, 1979, 1442, -249 | -0.0004621447727780156862 | 3.805e-15 | 3.805e-25 | 3.805e-35 | 3.805e-45 |
| 4 | 1888, -2182, 1794, 2237, 426, -1439 | -0.0004940834141785914708 | 9.329e-16 | 9.329e-26 | 9.329e-36 | 9.329e-46 |
| 1.2 | 665, 652, -1138, 1255, 1284, -1677 | 0.01395886658039215761 | 1.024e-12 | 1.024e-22 | 1.024e-32 | 1.024e-42 |
| 1.2 | -2337, -737, 2, 640, 309, -175 | 0.04109880086356996634 | 1.688e-12 | 1.688e-22 | 1.688e-32 | 1.688e-42 |
| 1.2 | -1533, -2114, -1127, 1979, 1442, -249 | 0.003047122674168207223 | 4.180e-14 | 4.180e-24 | 4.180e-34 | 4.180e-44 |
| 1.2 | 1888, -2182, 1794, 2237, 426, -1439 | 0.001069109708184858998 | 4.229e-15 | 4.229e-25 | 4.229e-35 | 4.229e-45 |

The differences shrink by roughly $10^{10}$ per factor $10^5$ in step size, as expected for the centered stencil.

### Scope

I found no definition that required choosing between different numerical conventions beyond the parity and normalization readings stated above. I completed all nine cases. I did not bound quadrature and basis truncation rigorously, certify the exact eigenvalues, or prove an inequality connecting $L$ to an exact physical energy. I evaluated the requested expression for $L$. I used the independent angular integration only for $R=5$ and the Cartesian check only for the two indicated files.

## Appendix — complete rerun code

Run from the supplied working directory with the nine original JSON files and supplied Python packages. The following shell block extracts the five Python listings from this Markdown file into a new directory and runs them sequentially. The first program writes rows with $R$, precision, $J$, $C$, norm, energy, residual, relative accuracy bits and elapsed time, plus diagnostic lines. The levels program writes $R,N_x,N_y$, precision, Newton steps, seed size, $g,o$. The results program uses those two files, prints adjacent-run maximum changes in execution order with zero-based indices, then the two result tables in paired rows and selected $L$ comparisons. The remaining programs print the checks. Timings and last floating-point digits can vary.

```sh
cd /work
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/work/pkgs
set -e
mkdir -p rerun
python3 - <<'PY'
import re, pathlib
text=pathlib.Path("reading.md").read_text()
files=re.findall(r'^### (\w+\.py)\n\n```python\n(.*?)^\x60{3}$',text,re.M|re.S)
assert len(files)==5
for name,code in files:
    (pathlib.Path("rerun")/name).write_text(code)
PY
python3 rerun/main.py > values
python3 rerun/levels.py > levels
python3 rerun/results.py
python3 rerun/points.py
python3 rerun/second.py
```

### main.py

### levels.py

### points.py

### second.py

### results.py

