| R | \(\langle u,u\rangle\) | E | \(\tau\) | g | o | L | Digits trusted |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 1.375 | 9.977079954307780324 | -1.174345943195412577 | 0.00000564487057199238779 | -1.293459632395407811 | -0.609223914028449132 | -1.174387351720965161 | ≥18 significant |
| 1.4 | 10.149036488748157955 | -1.174475425614180794 | 0.00000556488045283067454 | -1.284269242342499661 | -0.612079976427185141 | -1.174517190540799353 | ≥18 significant |
| 1.425 | 10.320866693438125911 | -1.174372663963906087 | 0.00000550816808231843733 | -1.275230199096803228 | -0.614904847291692344 | -1.174414982730326465 | ≥18 significant |
| 1.5 | 10.833915482414212959 | -1.172854794357604502 | 0.00000547650296481687347 | -1.248989872121644287 | -0.623168202127746348 | -1.172900099682264189 | ≥18 significant |

**Status.** Rounded numerical results in atomic units. The error analysis below encloses the integrals by ball arithmetic with a separate analytic quadrature allowance, and brackets the ionic levels by tests on both sides. The displayed roundings are stable over those intervals. The norm column is the squared norm. The last column refers to all six computed quantities in the row.

## Thresholds and interpolation

For every row \(g-1/2<2o\), so \(\rho=1/R+g-1/2\) and \(v=-g-1/2\). I used
\(e_0=2g+1/R,\ \alpha=E-e_0,\ L=e_0+\alpha^2(v-\alpha)/[\alpha(v-\alpha)+v\tau]\).
Both \(\alpha\) and \(v-\alpha\) are strictly positive.

| R | \(e_0\) | \(\rho\) | \(\alpha\) | \(v\) | \(v-\alpha\) |
|---:|---:|---:|---:|---:|---:|
| 1.375 | -1.8596465375181 | -1.0661869051227 | 0.6853005943227 | 0.7934596323954 | 0.1081590380727 | 
| 1.4 | -1.8542527703993 | -1.0699835280568 | 0.6797773447851 | 0.7842692423425 | 0.1044918975574 | 
| 1.425 | -1.8487060122287 | -1.0734758131319 | 0.6743333482648 | 0.7752301990968 | 0.1008968508320 | 
| 1.5 | -1.8313130775766 | -1.0823232054550 | 0.6584582832190 | 0.7489898721216 | 0.0905315889026 | 

For the line \(a_*R+b_*\) through the two endpoint values \(R_i^2L_i\), the derivative after dividing by \(R^2\) is \(-(a_*R+2b_*)/R^3\). All three slopes are negative and all intercepts positive. Each stationary point \(-2b_*/a_*\) is interior and gives the minimum \(-a_*^2/(4b_*)\). The calculation uses unrounded endpoint balls.

| Interval | Minimizing R | Minimum of the supplied lower-bound function | Downward rounding for use as a lower bound |
|:---|---:|---:|---:|
| [1.375, 1.4] | 1.39163030163457876 | -1.174559170154911115 | -1.174559170154912 |
| [1.4, 1.425] | 1.40890880086964854 | -1.174564752462750187 | -1.174564752462751 |
| [1.425, 1.5] | 1.44292313193267868 | -1.174600800981021350 | -1.174600800981022 |

## Hamiltonian and singularities

I read even and odd as inversion parity about the midpoint. The ionic energies omit the proton repulsion. I ignored both “s” and “h2plus”. I used both summands of each input row even for a repeated monomial. All four exponents satisfy \(a=0.8R\), but I used the rational field directly.

Write \(h=R/2,\ b=2a,\ (x,X,y,Y)=(x_1,x_2,y_1,y_2),\ r=r_{12},\ D=x^2-y^2,\ J=X^2-Y^2\).
The two one-particle volume factors are \(h^3D\,dx\,dy\,d\phi_1\) and its exchanged version. The distances to A and B are \(h(x\pm y)\). Put

\[
 r e^{a(x+X)}Hu=A+B/D+C/J,
\]
where \(C\) is the exchange of \(B\). For a symmetrized polynomial term \(f r^p\) in \(U\), set \(d_x=\partial_x-a,\ d_y=\partial_y\) and
\[
 Kf=(x^2-1)d_x^2 f+2x d_x f+(1-y^2)d_y^2 f-2y d_y f.
\]
The additions to \(A,B\) are
\[
\begin{aligned}
 \Delta A&=(1+r/R) f r^p-p(p+1)fr^{p-1},\\
 \Delta B&=-r^{p+1}\left[Kf/(2h^2)+2xf/h\right]\\
 &\quad-\tfrac p4 r^{p-1}\sum_{s=\pm1}
 (d_x+s d_y)f\,(x-sy)\left[(x+sy)^2-(X+sY)^2+r^2/h^2\right].
\end{aligned}
\]
Terms multiplied by \(p=0\) are dropped. Here the axisymmetric Laplacian acting on the exponential times \(f\) supplies \(K/(h^2D)\). Each electron contributes \(p(p+1)r^{p-2}\) when its Laplacian hits the distance power. For the cross term, use
\(\nabla_1 r_{1A}\cdot\nabla_1 r^2=(r_{1A}^2-r_{2A}^2+r^2)/r_{1A}\)
and the B version, then the chain rule. These formulas apply off the coincidence sets and give the weak action as well. The functions being differentiated have bounded first derivatives locally, with vanishing surface flux through shrinking spheres around the cusps. There is no contact term.

Use an integration functional with weight
\[
 (2\pi)^2 h^6 e^{-b(x+X)}\,dx\,dX\,dy\,dY\;\frac{d\phi}{2\pi r},
\quad x,X\ge1,\quad -1\le y,Y\le1,\quad 0\le\phi<2\pi
\]
where \(\phi=\phi_1-\phi_2\). The following are its arguments, using exchange symmetry **inside the integral**.

| Integral | Argument |
|---|---|
| \(N\) | \(rU^2DJ\) |
| \(H_1\) | \(U(AD+2B)J\) |
| \(T(s)\) | \((F_s D+4B)F_s J+2BC,\quad F_s=A+s rU\) |
| \(Z\) | \(2 B^2 J/D\) |

Thus \(E=H_1/N\), and
\[
 \tau=\frac{T(0)+Z-E[T(1)-T(-1)]/2+
 E^2\{[T(1)+T(-1)]/2-T(0)\}}{N}.
\]
The single remaining \(1/D\) is integrable at the corners, where it behaves like the reciprocal of a sum of two small positive coordinates. The \(1/r\) is locally integrable in relative 3-space. Even for \(Z\), the second electron carries the full volume factor, so integrating its Coulomb singularity over a bounded region is uniformly finite. No excluded balls or smoothing were used.

## Main integration

I kept the polynomial reductions over the rationals. Define \(S(x)=x^2-1\),
\(W^2=S(x)S(X)(1-y^2)(1-Y^2)\) and \(z=W\cos\phi\). Then
\[
 r^2=h^2(x^2+X^2+y^2+Y^2-2-2xXyY-2z).
\]
After allowing for the weight \(1/r\), the even powers use this substitution and the elementary cosine moments. Odd powers including \(-1\) use the substitution for all but \(1/r\).

For clarity, the precise Neumann expansion convention for that last factor is given below. Superscript \((m)\) means ordinary differentiation, \(Q_n\) is real on \(x>1\), and \(x_<,x_>\) order \(x,X\).
\[
 \frac1r=\frac1h\sum_{n=0}^\infty\sum_{m=0}^n
 (2n+1)(2-\delta_{m0})(-1)^m
 \left[\frac{(n-m)!}{(n+m)!}\right]^2
 W^m\cos(m\phi)\,
 P_n^{(m)}(y)P_n^{(m)}(Y)
 P_n^{(m)}(x_<)Q_n^{(m)}(x_>).
\]
This is the separated Coulomb Green function, with the radial coefficient fixed by the derivative jump and the angular coefficient by associated Legendre orthogonality. For a term \(x^i X^j y^k Y^l z^t\), the azimuthal average contributes
\(2^{-t}\binom{t}{(t-m)/2}\) for \(0\le m\le t\) of the same parity as \(t\), zero otherwise. Write \(q=(t+m)/2\).
The \(Y\) integral is that of \(Y^l(1-Y^2)^q P_n^{(m)}(Y)\). It vanishes for \(n>l+t\) by \(m\) integrations by parts, since \(q\ge m\). Thus the projection is **finite**, also for \(Z\), since the denominator is on the other electron. One can project at distinct \(x,X\) first, avoiding any requirement of pointwise convergence at coincidence. The even-power case uses just the elementary average, implemented with \(n=m=0\) and no radial Green function.

For \(y\), the same polynomial rule applies without the denominator. With \(1/D\), the polynomial numerator \(f(y)\) is even for the contributing terms. Put \(\ell(x)=\log[(x+1)/(x-1)]\). Subtract \(f(x)\), divide the difference by \(D\) exactly, and add \(f(x)\ell(x)/x\) to the integrated polynomial. This treats the nuclear singularities analytically.

For the radial integration factor out \(e^{-2b}\), writing \(e_x=e^{-b(x-1)}\). Set
\[
 P=S^m P_n^{(m)},\qquad S^m Q_n^{(m)}=V+P\ell/2 .
\]
These \(P,V\) are polynomials. At \(m=0\),
\(V=-\sum_{j=1}^n P_{j-1}P_{n-j}/j\). Differentiating and using \(S\ell'=-2\) gives the recurrence in the code. Each radial variable retains a factor \(S^{q-m}\).

For any polynomial \(f\), let \(A_f=\sum_{d\ge0} f^{(d)}/b^{d+1}\), so \(\int_x^\infty e_X f(X)\,dX=e_x A_f(x)\).
For \(g(X)=X^j S(X)^{q-m}\), put
\[
 A_*=A_{gP},\quad
 d_*=\frac{A_*(x)-A_*(-1)}{x+1}-\frac{A_*(x)-A_*(1)}{x-1},
 \qquad B_*=A_{gV+d_*/2}.
\]
Splitting at \(X=x\) and integrating the logarithm by parts gives the full \(X\) integral of the radial kernel times \(g e_X\),
\[
 A_*(1)(V+P\ell/2)+e_x(P B_*-V A_*)+
 \frac P2 [A_*(-1)F_+ - A_*(1)F_-],
\]
where \(F_-=E_1(b(x-1)),\ F_+=e^{2b}E_1(b(x+1))\) and \(E_1(z)=\int_1^\infty e^{-zu}du/u\). In the even-power case simply use \(A_g(1)\).

Consequently each of the six integrals, apart from the common \((2\pi)^2 h^6 e^{-2b}\), is the integral in \(x\) of \(e_x/x\) times a sum of polynomials multiplying
\[
 (1,\ell,e_x,F_-,F_+),\qquad \ell(1,\ell,e_x,F_-,F_+).
\]
I combine identical terms before converting to real balls. The code checks degree at most 36 and total absolute coefficient sum below \(10^{17}\) for each row.

### Error control for the remaining integral

I used \(x=1+\exp s\) and the trapezoidal sum with step \(1/M\) including both end samples. The fine run used \(M=40,\ -200\le s\le6\) and 352-bit Arb arithmetic. Here is my bound on errors *outside* the ball arithmetic. On \(|\Im s|\le1\), write \(u=e^{\Re s}\). The integrand is analytic there, \(\Re(e^s)>u/2,\ |x|\ge1\), and
\[
 |\ell|\le\log(1+4/u),\quad |F_\pm|\le E_1(u)\le1+(-\log u)_+ .
\]
Use the integral of \(1/(e^s+t)\) from 0 to 2 for the logarithm. For \(F_+\) the prefactor cancels at most the extra decay in the integral for \(E_1\). Including the Jacobian, an absolute majorant is
\[
 10^{17} u e^{-u}(1+u)^{36} (3+(-\log u)_+)^2 .
\]
Its integral along either edge is below \(10^{61}\), using \(ds=du/u\), splitting at 1, and bounding the upper piece without the \(10^{17}\) by \(9e\,36!\). The infinite trapezoidal error is at most \(2\cdot10^{61}/(\exp(2\pi M)-1)\), from shifting the Fourier integrals of the nonzero sampling harmonics to the two edges and summing the geometric series. Both omitted tails are monotone in the majorant, so the omitted sums times step are bounded by its corresponding integrals. Below \(s=-200\) use \(2\cdot10^{17} e^{-200}(203^2+406+2)\). Above \(s=6\) use \(10^{18}(1+e^6)^{36}\exp(-e^6)\), bounding the polynomial's logarithmic derivative in \(u\) by \(36/(1+e^6)\). In total \(10^{-43}\) per integral is ample. I add this radius before taking ratios. Only the fine run includes this allowance.

## One electron

For electronic energy \(\epsilon<0\), put \(p=h\sqrt{-2\epsilon}\) in this section. In the azimuthally constant subspace the form of \(2h^2 D(H_{\rm ion}-\epsilon)\) with flat measure separates as
\[
 R_p=-\partial_x S\partial_x+p^2x^2-4hx,\qquad
 A_p=-\partial_y(1-y^2)\partial_y-p^2 y^2 .
\]
Test the signs of \(R_p+\lambda\) and \(A_p-\lambda\). For the angular matrix use normalized Legendre polynomials of degrees \(j=0,2,\ldots\) or \(1,3,\ldots\). With \(d_j=j^2/(4j^2-1)\) the diagonal is
\(j(j+1)-p^2(d_j+d_{j+1})-\lambda\), and the off-diagonal to \(j+2\) is \(-p^2\sqrt{d_{j+1}d_{j+2}}\) by the multiplication rule for \(y\).

For the radial matrix use normalized Laguerre functions \(e^{-t/2}L_n(t)\), \(t=2p(x-1)\), dropping a common measure constant. The operator \(K=-\partial_t t\partial_t+t/4\) has eigenvalues \(n+1/2\), and multiplication by \(t\) has diagonal \(2n+1\) and upper entry \(-(n+1)\). Direct substitution gives
\(R_p=4pK+(tK+Kt)/2+1/2+p^2-4h-ct,\ c=2h/p\).
The diagonal including the shift and the upper entry are
\[
 2p(2n+1)+(2n+1)(n+1/2-c)+1/2+p^2-4h+\lambda,\qquad
 -(n+1)(n+1-c).
\]
I eliminated both tridiagonal matrices from the high end, recursively replacing the next diagonal by its value minus the squared link divided by the last pivot. Newton iteration locates simultaneous zeros of the two final pivots. The root search only supplies candidates.

For each candidate I tested \(\epsilon\pm10^{-25}\), changing \(\lambda\) by \(\pm 2h^2 10^{-25}\) respectively. At the higher energy, both finite matrices have a negative last remaining pivot with all previously eliminated pivots positive, giving a negative product trial form. At the lower energy both are positive even after subtracting the absolute omitted link from the last retained diagonal (a conservative \(p^2\) for the angular one). This suffices because the same link cost can be charged to the first tail diagonal by \(2|uv|\le |u|^2+|v|^2\). The radial tail diagonal minus both link magnitudes is
\(2p(2n+1)+p^2-4h+\lambda>0\) for \(n\ge100\).
In the angular tail \(j\ge36\) even \(j(j+1)-3p^2-\lambda>0\). These use \(1/2<p<2,\ h<1,\ |\lambda|<3\). The finite expansion test extends to the regular form domain. For instance smooth test functions supported away from the coordinate endpoints have rapidly decreasing coefficients by repeated use of \(K\) and the Legendre operator, while the matrix entries grow at most quadratically. Such functions form a core by cutoff at infinity and logarithmic cutoffs at the linearly vanishing derivative weights at the finite endpoints.

This brackets the bottom in each azimuthally constant parity sector. For \(|m|\ge1\), split the electronic operator into the two hydrogenic pieces \(-\Delta/4-1/r_A\) and \(-\Delta/4-1/r_B\). Each has lower bound \(-1/(|m|+1)^2\) in that subspace by hydrogenic scaling and the angular momentum restriction. Their sum is at least \(-1/2\), higher than both computed levels. Thus the odd level also accounts for possible nonzero azimuthal angular momentum.

## Checks

### Different angular integration at \(R=1.4\)

I recomputed both \(N\) and \(H_1\) by random-direction projection identities, integrated deterministically. This check shares the Hamiltonian polynomials but uses no Neumann series, expansion of \(r^2\) in the relative azimuth, or numerical radial mesh. For a vector \(\mathbf d\) of length \(r\) and uniform direction \(\mathbf n\),
\[
 r^p=(p+1)\mathbb E|\mathbf n\cdot\mathbf d|^p\quad(p\ge0),\qquad
 r^{-1}=2\mathbb E\,\delta(\mathbf n\cdot\mathbf d).
\]
Indeed the projected cosine is uniform on \([-1,1]\). Symmetrize the two radial orders so \(x\ge X\). At fixed \(x\), the electron vector in units of \(h\) is \(\operatorname{diag}(\sqrt{S},\sqrt{S},x)\) applied to a unit sphere vector of axial cosine \(y\). Put \(c=n_z\), \(A=\sqrt{S(x)+c^2}\). Its projection is \(At\) with \(t\) a new polar cosine. The other electron has projection \(u\) with \(|u|\le\sqrt{S(X)+c^2}\le A\). Conditional on \(t\),
\[
 y=\frac{xc\,t+\sqrt{S(x)(1-c^2)(1-t^2)}\cos\psi}{A},
\]
with \(\psi\) uniform. Expand \(y^k\) by elementary cosine moments. For odd \(p\), the remaining \(t\) integrals use \((p+1)A^p\int_{-1}^1 t^i|t-u/A|^pdt\), split at \(u/A\). For \(p=-1\) use \(2(u/A)^i/A\). Integrate each resulting \(Y^l u^v\) by expanding
\(u=XcY+\sqrt{S(X)(1-c^2)(1-Y^2)}\cos\psi'\).
Even \(p\) needs only the binomial expansion for both projections. All these cosine integrals keep the full polar measures \(dy,dY\), and the direction average reduces by parity to \(0<c<1\).

The remaining odd-power integrals \(I_{k,a}=\int_0^1 c^{2k}(S+c^2)^{a-1/2}dc\) use \(I_{0,0}=\ell/2\) and integration by parts,
\[
 (2a+1)I_{k,a}=x^{2a+1}-(2k-1)I_{k-1,a+1}\quad(k>0),
\qquad
 (2a+2)I_{0,a+1}=x^{2a+1}+(2a+1)S I_{0,a}.
\]
The temporary common denominator \(x^{40}S^{20}\) cancels exactly, checked by division. Integrate \(X\) from 1 to \(x\) by polynomial tails. For the final polynomial and logarithm integral with decay \(d=b,2b\), use the same integration by parts as above, now at 1. The endpoint limit uses \(E_1(z)+\log z\to-\gamma\). The appendix gives the full formula in function “exact”.

| Bits | \(N\) by projection | \(E\) by projection | Upper bounds on printed ball radii for \(N,E\) before shortening here |
|---:|---:|---:|---:|
| 128 | 10.149036488748157954859382027932 | −1.174475425614180793776493890618 | \(7\,10^{-34},9\,10^{-35}\) |
| 192 | 10.149036488748157954859382027932 | −1.174475425614180793776493890618 | \(3\,10^{-53},7\,10^{-54}\) |
| 256 | 10.149036488748157954859382027932 | −1.174475425614180793776493890618 | \(2\,10^{-72},4\,10^{-73}\) |

The 256-bit check agrees with the main 320-bit sampled midpoints to better than \(10^{-65}\) for both, and falls within the fine-run enclosures.

### Cartesian differentiation

I generated four six-coordinate points with seed 7381 and used them at every \(R\), with A on the negative axis and B on the positive axis. I evaluated the original JSON sum directly at the center and 12 displaced points for the centered second differences in the six Cartesian directions. The following are the absolute discrepancies in \(Hu\) at 256 bits for \(R=1.4\). Divide the coordinate integers by 100 for bohr.

| Coordinates × 100 | Analytic \(Hu\) | step \(10^{-4}\) | \(10^{-8}\) | \(10^{-12}\) |
|---|---:|---:|---:|---:|
| −96, −13, −36, 10, −94, −22 | −0.1408499551360263 | 1.3784e−10 | 1.3784e−18 | 1.3784e−26 |
| 4, 11, 112, 25, −63, −30 | −0.2866357735562191 | 6.3400e−9 | 6.3400e−17 | 6.3400e−25 |
| −3, −2, −99, 105, −5, −75 | −0.1664482296878882 | 1.8439e−8 | 1.8439e−16 | 1.8439e−24 |
| 67, −20, 71, −8, −143, −89 | −0.09873703800922789 | 7.5771e−10 | 7.5771e−18 | 7.5771e−26 |

Across all 16 cases the maxima were \(3.079\,10^{-8},3.079\,10^{-16},3.079\,10^{-24}\) rounded up. Repeating at 192 bits gave the same second-order pattern.

### Convergence and cancellation

Here are conservative upper bounds on absolute differences from the fine run over the four R values. For each sampled sum I included its printed arithmetic radius when comparing. The last line gives the fine-run printed radii including the quadrature allowance. The first runs are diagnostics.

| Bits | M | s range | \(N\) | E | \(\tau\) |
|---:|---:|:---|---:|---:|---:|
| 192 | 12 | [−100, 5] | 1e-38 | 1e-39 | 1e-7 |
| 256 | 18 | [−150, 5] | 1e-43 | 1e-44 | 1e-23 |
| 320 | 24 | [−200, 6] | 1e-43 | 1e-44 | 1e-39 |
| 352 | 40 | [−200, 6] | 1e-44 | 1e-44 | 1e-43 |

For example, at R = 1.4 the 192-bit result for the residual was only 5.565e−6 with printed radius 8.68e−10. The 256-bit result was 5.56488045283067454e−6 with printed radius 5.12e−24. The 320-bit result was 5.564880452830674537922990348345488e−6 with printed radius 4.16e−40. The large loss in the squared nuclear term is why I used both exact coefficient collection and high precision. These intermediate radii cover arithmetic in the sampled sums.

For the ion, the maximum changes from the largest unmodified matrix, over all eight levels, were as follows. These are numerical convergence diagnostics. The adjacent energy sign tests described above are independent of the Newton stopping rule and derivative step.

| Radial size | Angular size per parity | Bits | Maximum absolute change, rounded up |
|---:|---:|---:|---:|
| 12 | 5 | 160 | 1.77e−11 |
| 28 | 8 | 192 | 3.69e−17 |
| 56 | 12 | 256 | 7.11e−24 |
| 100 | 18 | 320 | reference |
| 100 with tail charge | 18 with tail charge | 320 | 3.53e−31 |

## Scope and limitations

I used the proposed formula and interpolation inequality as given. I did not independently prove the two-electron lower-bound theorem or determine the actual molecular minimum. The minima above describe the supplied piecewise bound. The independent projection calculation checks the norm and energy at one separation. I did not repeat the squared residual by that method. The Cartesian checks are numerical tests at regular points. The enclosures depend on the stated analytic reductions and the correctness of the implementation and Arb operations. In development I found a sign mistake in combining the cross term of the squared residual. I corrected it to the minus sign in the displayed formula and reran all four cases. Only the corrected calculation is reported here.

## Appendix — rerunning from this file

The following five Python blocks are the complete numerical source. Run the shell block in /work with the four input JSON files, the supplied pkgs and this report. It creates the five named scripts from the report. The main script prints all resolutions, the threshold checks and minima. For just the fine run and final answers use `python3 report.py quick`. The other scripts print the ionic convergence study, projection check and finite differences. Runs are sequential with one FLINT thread. No downloads or external data are needed.

```sh
cd /work
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/work/pkgs
python3 - <<'PY'
from pathlib import Path
import re
s=Path("reading.md").read_text()
parts=re.findall(r"^### (\w+\.py)\n\n```python\n(.*?)^\x60{3}$",s,re.M|re.S)
assert len(parts)==5
for name,source in parts:
    compile(source,name,"exec")
    Path(name).write_text(source)
PY
python3 report.py
python3 ion.py
python3 cross.py
python3 fd.py
```

### solve.py

### ion.py

### report.py

### cross.py

### fd.py
