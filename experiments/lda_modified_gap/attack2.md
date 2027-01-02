| Item in the supplied note | Verdict | Reason or repair |
|---|---|---|
| Opening answer, lines 5–18 | HOLDS AFTER REPAIR | The conditional mathematical answer holds. Label the crystal entries as results of particular discrete searches, give cutoffs, and round upper bounds outwards. |
| §1 model, unbounded potential example, regularity under (S) | HOLDS | A single occupied offending mode integrates $1/\lvert k_1\rvert$ to infinity. Under (S) the density bootstrap works. |
| Lemma 1 and the zone-mean remark | HOLDS | Use block invariance and one chemical potential. Equality of the masses is integrated. |
| Lemma 2 | HOLDS | The column norm proof includes mixed states and vacuum. |
| Lemma 3 and sharp constants | HOLDS | Both endpoint estimates hold, with the stated constants sharp in the scalar range. |
| §3 strong kinetic inequality | NOT DECIDED | External statements unverified. The implication from the stated two trace estimates and the conversion of units hold. |
| Lemma 4 | HOLDS | The full-zone count and layer integral give $9(3\pi^2)^{2/3}/70$ for every lattice. |
| Theorem 1, including spin and supercells | HOLDS | Conditional on the kinetic inequality used. Lemma 4 gives an unconditional choice. |
| Corollary, energy inequality | HOLDS | Finite-energy invariant reference understood. Integrated negative traces suffice. |
| Corollary, uniform negative ranks under $QHP=0$ | FALSE | Occupy ever more high plane waves on ever smaller zone sets. Restore (S) or bound the occupied rank separately. |
| Corollary, warning about dropping $QHP=0$ | HOLDS | An off-diagonal coupling can lower the energy to first order with both diagonal tests positive. |
| Theorem 2, neighbourhood and supercell remark | HOLDS | Both signs justify the printed proof. The inverse volume scaling concerns the guaranteed radius for fixed margins. |
| §5 preliminary quadratic price remark | HOLDS AFTER REPAIR | Specify the decreasing branch $s\le1$ for the fixed-$u$ estimate. A linear charge alone fails at large $b$. |
| Theorem 3 and fallback bound | HOLDS | Use (S) also for the fallback, or at least block invariance with the requisite regularity. Arbitrary residuals require §8. |
| Finite interval test | HOLDS AFTER REPAIR | Use essential spectral edges for the asserted limit and an infimum for unattained edges. A pointwise worst-edge test is still sufficient. |
| No finite cover example | HOLDS | A face neighbourhood has positive measure, and every positive freeze raises the occupied edge. |
| Inequality (6), sufficient conditions (i) and (ii) | HOLDS | The cubic bound suffices. Uniform continuity of the optimized price follows by reducing to a compact scalar maximization. |
| §5 large supercells, both implications | HOLDS | With a.e. signs, possibly a new $\nu$, and $\theta=1$ allowed, one hole per supercell forces the two edges into order. |
| §6 conclusions from numbers | HOLDS AFTER REPAIR | The reported search margins are conditional diagnostics. No certified argon lower bound, no general mesh monotonicity. |
| §7 response and diamond remarks | HOLDS AFTER REPAIR | Symmetrize the response operator, assume the gap and regularity, distinguish sample data from bounds, and describe the actual one-sided remainder. |
| Theorem 4, also the Theorem 3 residual | HOLDS | The factor is $2/\tau$ with a spare $\tau$ per pair. A finite error requires a square-integrable residual. |
| §8 replacement density | HOLDS | Both potential corrections and the root-mean-square residual estimate have the right signs and factors. |
| §9 inequality (5) and extensions | HOLDS AFTER REPAIR | Use a nonnegative loss majorant, a supporting slope in vacuum and the majorant in later quadratic tests. Allow extended energies or add growth control. |
| §9 statements about the fits and GGA | HOLDS AFTER REPAIR | Samples cannot establish (5) on the half-line. Exclude the reported discontinuous fit. Gradient difficulties depend on the functional. |
| §10 literature and §16 second proof, external claims | NOT DECIDED | No source check possible. No proof here needs the historical assertions. |
| §10 identification of the quoted outside density with Lemma 2 | FALSE | With $B=Q\gamma Q$, disjoint occupied orbitals give a positive left side where $\rho_B=0$. |
| Lemma 5 | HOLDS AFTER REPAIR | Specify the quotient at $a=1$ or separate this case. The two inequalities and polynomial check work elsewhere. |
| (7) implies (8) | HOLDS | The coefficient is correct. Use jointly measurable families and a form inequality for an unbounded extension. |
| Line 343, “every $\lambda>0$” | FALSE | Positive measurable weights can have nonintegrable reciprocals. Require finite weighted density and admissible potentials. |
| Theorem 5, existence of radius and strictness | HOLDS | (8) must hold uniformly for the relevant variations. No double spending. Equality of states is a.e. |
| Theorem 5 residual | HOLDS | With the other hypotheses in force the second margin alone even suffices, by retaining the sublinear kinetic estimate below. |
| Theorem 5 larger periods and spin | HOLDS | For folding use the pair test or a folded (8). For spin use total holes and total particles separately before equating their sums. |
| Theorem 6 | HOLDS | Under the stated background hypotheses only the Hartree-adjusted coefficient need be below one. Fix the splitting parameter first. |
| Line 375, gap and strictly positive second variation | HOLDS | Under Theorem 6's assumptions the density map is compact in the transition norm. |
| Line 499, if “gap and aufbau” by themselves imply local minimality | FALSE | A small rotation into a flattened high-frequency cosine lowers the energy. Keep the quantitative hypotheses. |
| Lemma 6 | HOLDS AFTER REPAIR | The statement holds. Insert $\sqrt2$ in the column norm and replace formal point masses by columns. Both closed-gap endpoints work. |
| Theorem 7 and larger periods | HOLDS | With admissible measurable weights, vacuum conventions and the form reading of (D), the share accounting works even at $e=h=1$. |
| §13 warning about the crude layer test | HOLDS | Paying just for the pure particle term cannot certify a global minimum. An explicit construction below passes the crude test. |
| §14 example | HOLDS | Independent rational bound gives $\Delta E<-0.236$ Ha. The potential belongs to §1. |
| §15 search interpretations | HOLDS AFTER REPAIR | Keep the mesh, cutoff, weight class and levels scanned in the claims. A finite scan does not exclude the continuum. |
| §15 decreasing shares as a general argument | FALSE | Even the least hole share for a flat occupied level can increase between $8/9$ and $1$. A run-specific observation is possible. |
| §16 nonlocal projectors and comparison | HOLDS AFTER REPAIR | Bounded measurable nonlocal terms are fine in this model. Compare gap tests under common hypotheses only. The displayed three operator properties alone are insufficient. |

# Audit of the LDA lower bound

**Main finding.** I found no counterexample to the seven principal sufficient conditions with their natural form, measurability and state conventions. The uniform rank assertion in the corollary is wrong under its stated hypothesis. Several comments about what the tests imply are stronger than the proofs or data. In particular a bare self-consistent spectral gap gives no local theorem, and a successful sampled test gives no continuum certificate.

I use the original line numbers. In the proof sections below, $m$ denotes the normalized zone integral, $\Omega$ the cell volume, and states equal a.e. are identified. Reference projectors used in energy differences are states. Spectral extrema of measurable fields are essential extrema unless explicitly specified. Write $d(x)=c\rho^{1/3}$ and $v_0=8/9$. I use $p$ for a Bloch point when $k$ denotes the scalar in §13. Results of numerical optimization and the status of external facts are separated at the end.

## 1. Proved faults and counterexamples

### The corollary needs less than it asserts (lines 113–115)

On the unit cube split the zone into sets of normalized measures $2^{-j-1}$, $j=1,2,\ldots$, and a remainder. On set $j$ fill the $j$ plane waves of indices $(l,0,0)$ for $1\le l\le j$. Fill none on the remainder. Then $N=\sum j2^{-j-1}=1$, $\rho=2$, and the mean kinetic energy is finite by $\sum j^3 2^{-j}<\infty$. Take $V=0$. The Hartree potential vanishes, $H=T-4d/3$, and $QHP=0$. At $\nu=0$ the occupied test is $P(d-T)P$. All $j$ eigenvalues are negative since $T\ge\pi^2/2$ on those modes. There is no uniform rank bound even after deleting null sets.

The proof for the energy bound survives. For $0<\theta<1$, $M_Q$ is bounded below in form sense by $\frac12(1-\theta)QTQ-CQ$. Indeed a finite-kinetic reference has $\sqrt\rho\in H^1$, hence $\rho\in L^3$, its Hartree potential is bounded and the terms bounded by a constant plus $C\rho^{1/3}$ are infinitesimally form bounded. Min–max gives a uniform count and depth on $Q$. On $P$, the negative trace is bounded by $\operatorname{Tr}TP+C\operatorname{Tr}P$ plus potential integrals finite in the mean, using $\int\rho^{4/3}<\infty$. The rank is finite a.e. The trace inequality $\operatorname{Tr}MC\ge-\operatorname{Tr}M_-$ for $0\le C\le1$ proves the claimed lower bound. Under (S) uniform occupied rank follows separately.

Dropping invariance altogether really fails. Set $P$ equal to the constant mode, tune its diagonal to zero, put $H_{QQ}=Q(T+C)Q$ with $C$ large, and couple the constant to one smooth empty mode by $-r$. These choices are realized by subtracting the reference Hartree and exchange fields from the desired $H-T$. Both compressed tests can have strictly positive margins, e.g. at fixed $\theta<1$ and $\nu>d/3$. The same rotation in every fibre gives $-4r\epsilon+O(\epsilon^2)$. This also explains why “in any case” at line 163 cannot drop the block hypothesis. The frozen fillings can be positive with this coupling present.

### A gap alone, or a response test alone

Take the unit cube, the constant occupied mode at level 0 and $v=\sqrt2\cos(2\pi l x)$ at level $\Delta$. Compress $T$ to the orthogonal complement of the two and leave it there. This changes $T$ by uniformly bounded finite rank, since both vectors are smooth, with a constant shift of the external potential to offset exchange. The other levels exceed 4. Rotate the constant towards $v$ by angle $\alpha$ in every fibre. With $d=c2^{1/3}$ the coefficient of $\alpha^2$ in the energy difference is
\[
2\Delta+\frac{8}{\pi l^2}-\frac{16}9d .
\]
Here $\delta_1=4v$ per unit angle. At $l=4,\ \Delta=1/4$ it is negative. Thus the shorthand at lines 280, 286 and 499 cannot stand without the extra quantitative hypotheses. Line 375 explicitly asks for second-variation stability, which avoids this example.

Conversely, a small coefficient in (10) cannot replace the **indirect** gap. In the same two-mode construction split the zone into halves, each with a uniform coordinate $0<y<1$. On the first half use levels $(-y^2,4)$ for $(1,v)$, on the second $(-4,y^2)$. Keep the remaining compression as above. (S) holds at zero and all direct gaps are at least 4, so even $\Lambda\le v_0d/4<1$. Empty the constant on $y<2n$ in the first half and add $v$ on $y<2n$ in the second. The linear cost is $16n^3/3$, $\delta=2n\cos(4\pi l x)$, and the quadratic density contribution is
\[
n^2\left[\frac{1}{4\pi l^2}-\frac49 c\,2^{-2/3}\right]+O(n^3).
\]
It is negative for $l=4$. This transfer has $X=0$. Theorem 6 excludes it by $g_Q>0$.

### Two quantifier problems

* At line 343, use the constant occupied band, one zone coordinate $y$ uniform on $(0,1)$ and $\lambda=y$. Then $\rho_\lambda=+\infty$ everywhere. Even $\lambda=y^{-1}$ gives unbounded $U$ over the zone despite finite $\rho_\lambda$. An easy sufficient restriction is measurable weights bounded above and away from zero when $\rho>0$ has a positive minimum. More general weights are discussed below.
* At line 281 take two normalized smooth orbitals of disjoint support and replace the first projector by the second. Where the first is nonzero, the change in square roots squared is $\rho$ and $\rho_B=0$. For projectors the **full** squared difference has diagonal blocks $A,B$, and the reverse triangle inequality gives a bound by $\rho_A+\rho_B$. This is a different statement from Lemma 2. I cannot tell what the paper cited there actually says.

### Section 14 recomputed independently, with rational arithmetic

I used Fourier moments of nonnegative trigonometric polynomials, independently of the sine quadrature in the supplied program. In the centered zone the other nonzero modes have kinetic energy at least $\pi^2/2$. If $\mathcal I$ is the stated set of 38 indices, an explicit potential is
\[
 V_p=\tfrac43d I-T_0(p)|0\rangle\langle0|+
 \sum_{G\in\mathcal I}(e-T_G(p))|G\rangle\langle G|.
\]
It is measurable, uniformly bounded and self-adjoint. There is no small-norm or locality requirement in §1. The uniform occupied density gives zero Hartree field. Choose $0<\nu<e-v_0d$. Then (3) holds, and even a constant $U$ strictly between $v_0d$ and $e$ works in (7) for all pairs, with $F_0=v_0d/U<1$.

The trial function has 38 equal plane-wave coefficients $1/\sqrt{38}$ and unit norm. Count differences of indices. At frequencies $(6i,j,0)$ in cycles per cell the nonconstant density coefficients are $(1-|i|/19)$ times 2 for $j=0$ and times 1 for $j=\pm16$, $|i|\le18$. Thus with the origin omitted
\[
 H_c=\tfrac12D(\delta,\delta)=\frac1{2\pi}
 \sum_{i,j}'\frac{(1-|i|/19)^2\,b_j}{36i^2+j^2},\qquad b_0=4,\quad b_{\pm16}=1 .
\]
The constant exchange potential cancels by number conservation. Writing $I_m=\int_0^1|m^{-1/2}\sum_{j=0}^{m-1}e^{2\pi ijx}|^{8/3}dx$ gives exactly
\[
 \Delta E=4/25+H_c+2d(20/9-I_{19}I_2).
\]
The frequency rescalings preserve the integrals.

For reproducibility, the following is a short equivalent version of my integer convolution computation. For $Z=|\sum e^{2\pi ijx}/m|^2$, expand $Z^{4/3}=(1-(1-Z))^{4/3}$. All coefficients from degree two on are positive, so a partial sum from degree two onwards is a lower bound, also at $Z=0$ by continuity. The central coefficient computes the moment exactly.

~~~python
from fractions import Fraction as F

def moment(m, order, root):
    assert root**3 < m
    a, den, coef, val = [1], 1, F(1), F(1)
    for n in range(1, order+1):
        b = a
        for step in range(2):             # convolve with two boxes
            t, s = [], 0
            for i in range(len(b)+m-1):
                if i < len(b): s += b[i]
                if i >= m: s -= b[i-m]
                t.append(s)
            b = t
        b = [-u for u in b]
        for i,u in enumerate(a): b[i+m-1] += m*m*u
        a, den = b, den*m*m
        coef *= F(3*n-7,3*n)
        val += coef*F(a[len(a)//2],den)
    assert val > 0
    return m*root*val

X = moment(19,256,F(2668401,10**6))
Y = moment(2,32,F(1259921,10**6))
H = sum(F((19-abs(i))**2*(1 if j else 4),361*(36*i*i+j*j))
        for i in range(-18,19) for j in (-16,0,16) if i or j)
H /= 2*F(314159,100000)
d0 = F(9305,10000)
assert d0**3 < F(81,32)/F(355,113)
assert X*Y > F(24632,10000) and H < F(5161,100000)
assert F(4,25)+H+2*d0*(F(20,9)-X*Y) < -F(236,1000)
~~~

Here $3.14159<\pi<355/113$ and $d^3=81/(32\pi)$. The $\pi$ bounds follow by bracketing each arctangent in $\pi=16\arctan(1/5)-4\arctan(1/239)$ with 8 and 9 terms of its alternating series. The computed lower factors are above 2.19394 and 1.12273. This proves the requested sign with room to spare. The stronger bound is still only an upper bound on the energy difference.

## 2. Proved checks on §§12–13

### Lemma 5, including the boundary

Use $f(y)=y^{4/3}-4y/3+1/3$ in this section. The cross term in the squared norm of the two column families in Lemma 2 is $2\rho G$, with $G=2\operatorname{Re}m\sum w_i\bar u_i/\rho$. Thus $G^2\le(1-a)b$, and $s^2=1-a+b+2G$. These are joint pointwise relations after taking the mean.

For $s\ge1$ set $y=1+2G+b\ge1$. Monotonicity allows replacing $f(y-a)$ by $f(y)$. For fixed $b$ minimize
\[
 P(G)=v_0G^2+b^{4/3}-f(y)
\]
on the enlarged half-line $y\ge1$. Its second derivative is $16(1-y^{-2/3})/9$. At the minimum write $y=(1+r)^3$. Solving $P'=0$ gives $G=3r/2$ and $b=r^2(r+3)$, with a unique $r\ge0$. Substitution gives $f=2r^2+8r^3/3+r^4$. For $r>0$ the desired inequality reduces by positive division and cubing to
\[
 (r+3)^4-r(r+8/3)^3=4r^3+\tfrac{98}3r^2+\tfrac{2404}{27}r+81>0 .
\]
At $r=0$ the original difference is zero. Equality on this branch requires $a=b=G=0$.

For $s\le1$ let $q=\sqrt{1-a}>0$. Completing the square gives $s^2\ge(q+G/q)^2$. In particular $1-s\le1-q+|G|/q\le a+|G|/q$. Integrate $h''(s)\le16/9$ twice from 1 to get $h(s)\le v_0(1-s)^2$, strict for $s<1$. Apply Young with parameter $\sqrt{\bar a}$ to $(a+|G|/q)^2$ and use $a^2\le\bar a a$. The coefficients are $1/(1-\sqrt{\bar a})=\mu$ and $\bar a+\sqrt{\bar a}$. At $\bar a=0$ use $a=0$ directly. At $a=1$, $G=0$, $s^2=b$ and $h(s)\le1/3$ on this branch. Define the offending quotient to be zero there or give this separate bound. There is no unique limiting quotient as $q\downarrow0$, though it stays below $\sqrt b$. Equality in the stated lower-branch upper bounds again requires $a=b=G=0$.

At $s=0$, $b=q^2,\ G=-q^2$ and the loss is exactly $1/3$ in normalized units. There is no singularity in $h''$ there. Near 1,
\[
 h(1+z)=\tfrac89 z^2+\tfrac{40}{81}z^3+O(z^4).
\]
Taking $a=0,G=\pm\sqrt b$ and $b\downarrow0$ checks the leading constant. For large $b$, $s^2=b+O(\sqrt b+1)$, so the coefficient of $b^{4/3}$ cannot decrease. These sharpness statements are scalar. At $\rho=0$ do not form the ratios. The cross density and $\rho_A$ vanish a.e. there, and the loss is exactly $c\rho_B^{4/3}$.

### Frames, weights and normalization, lines 320–345

Under (S) the finite occupied dimension is uniformly bounded. Ordered eigenvalues and their spectral projections are measurable. One construction uses the measurable compact resolvent below the spectrum, the min–max formula on a countable dense set, and spectral projection by bounded Borel limits. On each multiplicity stratum project a fixed countable dense sequence onto each eigenspace, repeatedly choosing the first vector with nonzero remainder in Gram–Schmidt. This gives measurable orthonormal eigenvectors including at crossings. Ignore inactive indices. The same construction works in finite Ritz spaces. Measurable $L^2$ fields have jointly measurable representatives, for example by basis approximation. Under (S) one may use the continuous-in-$x$ versions from $H^2$. A basis-dependent weight has to be assigned in a chosen measurable frame. No continuous band labelling or invariance of an individual weighted test under degenerate rotations follows. The unweighted quadratic statement is invariant.

Put $I=m\sum |u|^2/U$, $J=m\sum U|w|^2$. Cauchy–Schwarz in counting measure times **normalized** zone measure gives $\delta_1^2\le16IJ$. Then
\[
 v_0 c\rho^{4/3}G^2=(2/9)c\rho^{-2/3}\delta_1^2
 \le 2[(16/9)c\rho^{-2/3}I]J .
\]
Integrating, (7a) bounds $\int J$ by $m\sum\langle w,(H-\epsilon)w\rangle$. This is exactly (8). In (7b) there is no free band or zone index. Test it a.e. in $x$. For $U=\alpha c\lambda\rho^{-2/3}\rho_\lambda$ with $0<\rho_\lambda<\infty$ where $\rho>0$, one has $I=\rho^{2/3}/(2\alpha c)$. Thus the prefactor in brackets is $8/(9\alpha)$. At $\alpha=8/9$ this gives one. Strict slack in the operator test can be used by increasing $U$ if the slack allows a uniform factor. Mere satisfaction at one gives no $F_0<1$.

Line 335 itself assumes bounded $U$. To extend it, require joint measurability, positivity and finiteness a.e. on the relevant support, and domination of $\int U|w|^2$ on the **whole** empty form domain by the stated quadratic form, for a.e. fibre and each active band. Equivalently one can prove the domination for every truncation and use monotone convergence. A test just on an unspecified smaller domain is insufficient. Apply weighted Cauchy–Schwarz directly to $u/\sqrt U,\sqrt U w$ where the integrals are finite. Tonelli and domination supply this integrability for finite transition energy. No estimate of $I$ by the same constant for $U\wedge L$ is needed. Allow $U=0$ on vacuum for §13, where the numerator also vanishes.

### Theorem 5 and variants

Use the nonnegative quantities $E_B,E_A$ of line 351. Compression of $\gamma^2\le\gamma$ gives $XX^*\le B-B^2$, $X^*X\le A-A^2$. In particular, for $w_i=Xu_i$ the transition energy
\[
 W=2m\sum\langle w_i,(H-\epsilon_i)w_i\rangle
 =2m\operatorname{Tr}[(H-\nu)XX^*]+2m\operatorname{Tr}[(\nu-H)X^*X]\le E_B+E_A .
\]
The traces use the corresponding diagonal blocks. The inequality follows by form positivity, including for unbounded positive operators by truncation. Because $\rho_A\le Mn\rho$, the integrated loss in Lemma 5 is at most
\[
 \mu F_0(E_B+E_A)+cLn^{1/3}E_B+2n v_0c R(\bar a+\sqrt{\bar a}).
\]
The $L$ estimate uses the entire $E_B$ as a comparison scale. Only the stated fraction is subtracted. The first inequality in (9) is necessary for the indicated substitution $E_B\ge2g_Q n$. The other remaining coefficient is nonnegative too. At zero the first slack tends to $1-F_0>0$, the second to $(1-F_0)(g_Q+g_P)>0$. Continuity gives one positive interval with $Mn<1$. At $n=0$ positivity forces $A=B=X=0$ a.e. At every other allowed $n$ the lower bound is strictly positive. If families differing only on a null set were treated as distinct, changing one fibre would trivially refute literal strictness. This proves strictness in the stated topology, without a uniqueness claim at larger distances.

* **Residual.** In the Ritz basis use $PHP$ and $QHQ$ in $W$. Retain the hypotheses giving the gap bounds, density and $L$ estimates, (8) and $n_0<1/M$. With the first inequality of (9) and the second slack at least $\tau'>0$, the preceding proof gives $2\tau'n-4r\xi\ge-2r^2/\tau'$ with $r^2=m\|QHP\|_{\rm HS}^2$ and $\xi^2=m\|X\|_{\rm HS}^2\le n$. This local error does not bound the global infimum.

  Even if line 359 intends **only the second margin** of (9), the result holds. A direct sign substitution then has a gap, which can be closed as follows. Keep the $2/3$ power in the estimate of line 141. Put $y=E_B/(2n)\ge g_Q$, $A_*=1-\mu F_0$, $D_*=1+2\beta$ and $C_*=c(2nS/\Omega)^{1/3}$. Before subtracting the density error $v_0 cR(\bar a+\sqrt{\bar a})$ or the residual, the per-$2n$ bound is
  \[
  F(y)=A_*(y+g_P)-C_*(2y+D_*)^{2/3}.
  \]
  Here $A_*>0$ follows from the second margin. At $y=g_Q$ the subtracted term is exactly $cLn^{1/3}g_Q$. Also $\beta\ge g_P$ by testing the kinetic lower bound on any occupied unit vector. The positive second margin gives
  \[
  F'(g_Q)> A_*\left[1-\frac{4(g_Q+g_P)}{3(2g_Q+1+2\beta)}\right]>0 .
  \]
  Since $F$ is convex, the smallest value occurs at $g_Q$, recovering the same $\tau'$ estimate. This also explains why the first sign condition, though used by the printed linearization, is conservative.
* **Folding.** For index $J=L^3$, a folded orbital has the primitive periodic part times the appropriate phase and $J^{-1/2}$. The folded mean of the sum of the $J$ contributions divided by $J$ reproduces the old mean. Thus $\rho$ and (7b) are unchanged and $M_{\rm sc}\le M$. Extend each primitive $U_{ip}$ periodically. Its quadratic form splits over the target blocks $p'$, so require (7a) for all accessible $p'$ for each source. For a given commensurate cell these are finitely many shifts, a.e. in the source. An a.e. assertion in product measure alone can miss the required graphs. The pair test suffices, and direct same-$p$ tests in general do not. A directly proved folded (8) would also do. Use $J n$ in (9) for $n$ per primitive cell, with the folded $S/\Omega$. This last ratio stays bounded above and away from zero along cubic dilations by Riemann summation. A fixed sufficient radius in total pairs therefore gives order $J^{-1}$ per cell. This says nothing sharp about the true basin.
* **Spin.** Apply the estimates to each channel with the fictitious doubled densities $2\rho_\sigma$ and half the closed-shell energy, apart from the common nonnegative Hartree remainder. Equivalently the physical coefficient is $2^{1/3}c$. Let $a_\sigma^*=m\operatorname{Tr}A_\sigma$ and $b_\sigma^*=m\operatorname{Tr}B_\sigma$. Only $\sum a_\sigma^*=\sum b_\sigma^*=:n_s$ is assured. Use $\bar a=Mn_s$ for each channel, and use $b_\sigma^*$ in its $L$ estimate, then bound $(b_\sigma^*)^{1/3}\le n_s^{1/3}$. Summing the half estimates gives (9) with $n_s$, the same $F_0$ and the doubled-density convention for $L$. If counting pairs by $n_s/2$, change the radius accordingly. One $\nu$ cancels. The spin statement cannot assume channel-wise number conservation.

### Theorem 6 and the meaning of stability

Let $Z=(2/9)c\int\rho^{-2/3}\delta_1^2$, $Y=D(\delta_1,\delta_1)/2$. Ordinary Cauchy–Schwarz gives $Z\le\Lambda W$ with $\Lambda=v_0 cR/(g_Q+g_P)$ finite. No smallness is required of it. Write $e_d=\rho_B-\rho_A$. Positivity of $D$ gives
\[
 \mu Z-\tfrac12D(\delta,\delta)
 \le(1-\theta)(Z-Y)+(\mu-1+\theta)Z+
 \frac{D(e_d,e_d)}{2\theta}.
\]
For unnormalized Fourier integrals $\widehat e$, use $|\widehat e|\le\|e\|_1$, $\sum|\widehat e|^2=\Omega\|e\|_2^2$ and Cauchy–Schwarz to get the stated $C_D=4\pi(\sum_{G\ne0}|G|^{-4}/\Omega)^{1/2}$. In particular, with $C_B=(S/\Omega)^{1/2}(2+(1+2\beta)/g_Q)$,
\[
 D(e_d,e_d)\le4 C_D n\,[C_B E_B+M n\|\rho\|_2] .
\]
The square-sum converges in dimension three. The mean mode is irrelevant.

Set $b_\theta(n)=(1-\theta)\Lambda_H+(\mu-1+\theta)\Lambda$. First choose fixed $0<\theta<1$ so $b_\theta(0)<1$. Next choose $n_0$ small enough that
\[
 b_\theta(n)+cLn^{1/3}
 +\frac{2 C_D n}{\theta}\big(C_B+M\|\rho\|_2/(2g_Q)\big)
 +\frac{v_0cR}{g_Q}(\bar a+\sqrt{\bar a})<1 .
\]
This sufficient inequality divides all errors by $E_B+E_A\ge2g_Q n$. It is the modified bracket meant at line 373. Literal (9) with $F_0=\Lambda$ may fail. No limit with $n/\theta$ uncontrolled is legitimate. This proves Theorem 6.

The gap, (S), density assumptions and finiteness of $M$ remain in force. In this setting positivity in every nonzero transition direction also yields a uniform margin. On the real transition space with squared norm $W$, the gap and ellipticity control the mean $H^1$ norm of $w$. The map to $\rho^{-1/3}\delta_1$ is compact into $L^2_x$. Truncating the spatial Fourier series of $w$ gives norm-small tails by Cauchy–Schwarz and $m\sum |u|^2=\rho/2$, with multiplier bounded in the resulting estimate by a constant times $\rho^{1/3}$. Each retained Fourier mode gives a Hilbert–Schmidt integral kernel in $(x,i,p)$ since $\int \rho^{-2/3}m\sum|u|^2<\infty$. The unweighted density map is compact as well and the Coulomb multiplier is bounded on the fixed cell. Thus a positive supremum of $(Z-Y)/W$ is attained by compact self-adjoint spectral theory. This explains why strict positivity works here. A finite sample of directions does not establish it.

No numerical lower bound on $\rho$ is needed for these estimates once $M$ is controlled. The density still enters (10) and the spectral data. The proof gives a one-sided error small compared with the positive linear energy. It does not prove a general cubic Taylor bound at vacuum. In a vacuum region a rotated-in orbital of amplitude $t$ can contribute order $|t|^{8/3}$. Also, Hartree cannot stabilize an opposite-spin change with zero total density variation.

### Layers, suprema and share accounting

For Lemma 6 let $L=(H-\nu_e)|_Q\ge0$ and $\Pi_s=1_{[0,s]}(L)$ on $Q$. Split the columns $\sqrt2 B_p^{1/2}e_j$ **on the left** by $\Pi_s$ and $Q-\Pi_s$. The low squared norm at $x$ is the density of $\Pi_s B\Pi_s\le\Pi_s$, hence at most $N(s,x)$. The high norm is at least $(\sqrt{\rho_B}-\sqrt N)_+$. Its square integrates over $x,s$ to $2m\operatorname{Tr}LB$ by Tonelli and spectral resolution. Line 389 omits the norm factor $\sqrt2$ in ordinary normalized direct-integral notation and uses a distribution as a vector. The column proof handles both issues. Use $L=(\nu_h-H)|_P$ for the other bound. At a gap edge zero levels have no layer cost. Inclusivity at a jump has no effect on the integral. The counts are jointly measurable via the measurable spectral families, and the layers are nonnegative measurable integrals.

For the scalar §13 functions put $\alpha=k\ge8/9$, $A_0=3-8/(3\alpha)$. In fact
\[
 t=A_0w+3w^2+w^3,\qquad
 g_\alpha(t)=\tfrac23 A_0w^2+\tfrac83w^3+w^4,\qquad w\ge0.
\]
For $1+2G+t\le1$ the expression in the supremum is nonpositive by Lemma 5 at $a=0$. On the other branch it is concave in $G$, with maximum at $G=4w/(3\alpha)$. This is feasible since $4/(3\alpha)\le3/2<\sqrt3$. Substitution gives the formula. In particular $g$ is continuous, increasing in $t$, and $f(1+t)\le g(t)\le t^{4/3}$, so the vacuum convention in (E) agrees with the large-$t$ limit.

For $h_\alpha(a)$ write $y=1+2G+t$. Feasibility implies $y\ge a$. The expression is at most $f(y-a)-f(y)\le4a/3$, and is nonpositive for $y-a\ge1$. Taking $G=t=0$ gives $J(a)\ge0$. One can truncate to $t\le(1+\sqrt2)^2$ since $y\ge(\sqrt t-1)^2$. With $G=z\sqrt{(1-a)t}$, $-1\le z\le1$, this is a maximum of a continuous function over a fixed compact set. Hence $h_\alpha$ is finite and continuous, $h_\alpha(0)=0$, $h_\alpha(1)=1/3$ (use $G=0$ and monotonicity of $f(t)-f(1+t)$). At $\rho=0$ the hole test has just $t=0$, right side zero. No division there. In the periodic infinite-dimensional model the particle count tends to infinity a.e. by completeness, for otherwise point evaluation would be bounded on a full orthonormal expansion there. More directly a finite-measure set with count bounded at all energies would give finite trace of its indicator compressed to $Q$, impossible since $P$ has finite mean rank. Thus the particle layer is finite for finite $t$ a.e. The hole count reaches $\rho$ for large $s$. In finite models it is enough to test up to the local capacity, with infinite layer above capacity.

For Theorem 7 let $a_e=1-e$, $a_h=1-h$ and
\[
 R_g=\epsilon_+-\epsilon_--e(\epsilon_+-\nu_e)-h(\nu_h-\epsilon_-).
\]
After the two layer payments the remainder is exactly
\[
 2a_e m\operatorname{Tr}(H-\epsilon_+)B+
 2a_h m\operatorname{Tr}(\epsilon_--H)A+2nR_g .
\]
All three terms have nonnegative coefficients. This identity proves the substitution of $XX^*,X^*X$ immediately since $\xi^2\le n$. Equivalently if $a_e>0$ take $\nu'=\epsilon_+-R_g/a_e,\ \nu''=\epsilon_-$. If $a_e=0<a_h$ use $\nu'=\epsilon_+,\ \nu''=\epsilon_-+R_g/a_h$. They need only satisfy the indicated one-sided bounds. If $e=h=1$, $R_g=\nu_e-\nu_h$, and the scalar term alone remains. The auxiliary equation is then soluble only for equal levels and is unnecessary.

The bracket before subtracting $U$ in (D), on the target space, is
\[
 a_e(H-\epsilon_+)+a_h(\epsilon_--\epsilon_i)+R_g .
\]
It must dominate multiplication by $U$ in form sense. A negative direction makes the test fail. A null direction must be annihilated by $U^{1/2}$, so a generalized quotient with positive numerator there is infinite. On a kernel with both zero, test the remaining form directly, without inverting the singular operator. With the last gap inequality the bracket is automatically nonnegative. Substitution yields $2m\sum\int U_i|w_i|^2\ge\alpha c\int\rho^{4/3}G^2$ by the same weighted estimate. The vacuum loss was already covered by (E). No energy is used twice. For a folded crystal the spectral counts are unchanged by the normalization explained above, and the target in (D) must range over accessible blocks. A zero-energy difference is allowed.

### A counterexample to general monotonicity of the least hole share (line 491)

Take a flat occupied band at energy zero, $\rho$ constant positive, and fix $\nu_h>0$ in the gap. Then $\Phi^h_x(t)=\nu_h t$ up to $\rho$. The least required share is $(d/\nu_h)\sup_{a>0}h_\alpha(a)/a$. One can take $\nu_h=d$ and place the empty levels sufficiently high. I obtain the strict separation
\[
 \sup h_{8/9}(a)/a\le0.354,\qquad \sup h_1(a)/a>0.3557 .
\]
This does not contradict a particular observed trend on selected data. It rules out using such a trend to fill gaps in a parameter scan.

Here are details of the exact check. Write $q=\sqrt{1-a}$. For fixed $|G|$, on the potentially winning branch $s^2<1$ choose $G\le0$ and the smallest feasible $t=G^2/q^2$, since $g$ increases and $f$ decreases there. If $|G|/q>q$, lowering it to $q$ improves the result. Thus, including $q=0$ by its separate value, maximize
\[
 \frac{h(q-r)-\alpha q^2r^2-g_\alpha(r^2)}{1-q^2},\qquad 0\le r\le q<1.
\]
For $\alpha=8/9$ the formula above gives $g(r^2)\ge0.47r^3$, since $(8/3+w)/(3+w)^{3/2}>0.47$ for $0\le w\le0.6$ and $r\le1$. For $q\ge0.995$, $a\le0.01$ and Lemma 5 bounds the ratio by $8/900+(8/3)r-47r^3<0.354$ by differentiation. On the rest I used dyadic boxes. The following exhaustive integer test terminated after 6,633 visited boxes at maximum denominator 1,024. It upper bounds $h$ at the smallest argument and lower bounds the costs and the positive denominator separately. The cube test compares $s^{8/3}$ with the remaining nonnegative allowance.

~~~python
def box(i,j,d):
    if j>i or 200*i>199*d: return
    s = max(i-j-1,0)
    b = (1593*(d*d-(i+1)**2)*d*d + 4000*i*i*j*j + 2115*j**3*d
         -1500*d**4 + 6000*s*s*d*d)
    if b>=0 and b**3 >= s**8*4500**3*d**4: return
    assert d < 2**20
    for u in (2*i,2*i+1):
        for v in (2*j,2*j+1): box(u,v,2*d)
box(0,0,1)
~~~

For $\alpha=1$ use $q=0.41$, $r=0.31$. The defining equation gives $w<0.13$. Substitute that upper bound into $g$ and use $0.1^{8/3}>0.002$ in $h$. The resulting rational lower bound exceeds $0.35574$.

### Why the crude particle-layer test alone is insufficient

Here is a continuum construction illustrating the warning at line 404. On the unit cube let the occupied level be a smooth normalized mean-zero $u$ with $\int |u|^{8/3}>10$, obtained by concentrating a mean-zero bump. Replace it by $u(mx)$ with integer $m$ large, preserving the integrals. Give it level zero and give the constant function level $2d_*$, $d_*=c2^{1/3}$. On the complement compress $T$ and add $C>0$. All changes to $T$ are bounded for these fixed choices, including subtraction of the reference fields. Set $\nu_e=0$.

For $t\le 16$ the layer is at least $2d_* t+(C-2d_*)(\sqrt t-\sqrt2)_+^2$ for $C>2d_*$. This dominates $ct^{4/3}$ on that range. To see the large-$t$ assertion without a high-energy asymptotic, the complement count at energy $s$ is bounded by $K_0(1+s)^2$ uniformly in $C\ge0$. Indeed on the low spectral subspace the compressed unshifted kinetic operator has norm at most $s$, and the discarded components of $T$ are bounded by its action on the two smooth vectors. The $H^2$ evaluation bound on unit vectors gives the count by squaring, with a uniform zone constant. Hence $N(s,x)\le2+K_0(1+s)^2$, so for all sufficiently large $t$ the integral over $0\le s\le c_0\sqrt t$ gives at least $c_0 t^{3/2}/4$, with small fixed $c_0>0$. On the remaining compact range above 16 increase $C$ using the same elementary two-level lower bound. The crude test holds for all $t$.

Filling the constant instead costs $4d_*$ linearly. The exchange loss is
\[
 2d_*\left(1-\tfrac43\int |u|^{2/3}+\tfrac13\int |u|^{8/3}\right)>6d_*
\]
by normalization. The Hartree cost scales as $m^{-2}$ since all nonconstant frequencies are multiplied by $m$. Choose $m$ first and then $C$. This lower competitor is compatible with the crude test. In particular a missing hole payment alone can matter.

## 3. Proved checks on §§3 and 5

### Lemma 4 from the full zone

Take a fixed countable orthonormal basis and the measurable columns $\sqrt2 B_p^{1/2}e_j$. Their norm is in the direct integral over $p,j$ at each $x$. Finite mean trace makes the squared norm integrable. For finite mean kinetic energy this trace bound also follows by splitting at energy 1 and using $B\le1$ on the low part. Infinite right side is harmless in the extended inequality.

Write $\Pi_E=1(T_p\le E)$. The projected columns represent $\Pi_E B_p\Pi_E\le\Pi_E$ even if $B_p$ mixes low and high modes. For normalized plane waves and zone volume $(2\pi)^3/\Omega$ the low norm squared is bounded by
\[
 \frac2{\Omega|\mathrm{BZ}|}\int_{\mathrm{BZ}}\sum_G
 1_{\{|G+p|\le\sqrt{2E}\}}\,dp
 =\frac{2}{(2\pi)^3}\frac{4\pi}3(2E)^{3/2}
 =C_0 E^{3/2},\qquad C_0=\frac{2^{3/2}}{3\pi^2}.
\]
The translated zones tile space up to null sets for **any** lattice. We have used translation only for the free projector. No invariance of $B_p$ in $p$ was assumed. At a single point or in a finite quadrature this identity generally fails.

The triangle inequality on the whole column family gives the squared high norm at least $(\sqrt{\rho_B}-\sqrt{C_0}E^{3/4})_+^2$. Integrating in $x,E$ on the high side gives $2m\sum_{G,j}T_{p,G}|\langle G,\sqrt{B_p}e_j\rangle|^2=2m\operatorname{Tr}TB$. Joint versions follow by Fourier approximation on bounded energy ranges, with Tonelli for the nonnegative sums. This works for infinite rank. Equivalently keep the first $j\le J$ columns, which give a positive contraction, and increase $J$ by monotone convergence. The lower side vanishes at zero density and otherwise substitution $E=z(\rho_B/C_0)^{2/3}$ gives the coefficient
\[
 C_0^{-2/3}\int_0^1(1-z^{3/4})^2dz
 =\frac{(3\pi^2)^{2/3}}2(1-8/7+2/5)
 =\frac9{70}(3\pi^2)^{2/3}.
\]
It is about $1.2305288572$, so rounding down to 1.2305 is safe. The other proposed value is about $2.2350865141$ if its premise holds. The respective $c^2/(4K)$ values are about 0.11082005 and 0.06101208. The stated one-sided decimal inequalities follow also by cubing with $3.14159<\pi<355/113$. There is no torus mean correction in this calculation.

### The scalar prices

For $t>0$, $h(1+t)\ge v_0t^2$ by the increasing second derivative. The small-$t$ limit in $w$ gives $w\ge v_0$. Lemma 3 gives $w\le v_0+1/(4\sigma)$ by maximizing $t^{2/3}-\sigma t^{4/3}$. Conversely
\[
 h(1+t)\ge t^{8/3}-\tfrac43t^2
\]
because $(1+t)^{8/3}-t^{8/3}-1-8t/3$ is increasing from zero. Hence
\[
 U_\theta\ge c^2/(4\theta K)-4d/3 .
\]
These bounds justify the vacuum value and the divergence used in §5. The supremum defining $w$ is measurable by rational approximation, finite and continuous for $\sigma>0$ by convexity in $\sigma$. The two bounds squeeze $U$ continuously at vacuum for $\theta$ away from zero.

At $b=0$, $J(a)\le a^2/3$ follows on putting $z=(1-a)^{1/3}$, since $a^2-3J(a)=z^3(2-3z+z^3)\ge0$. For $s\le1$, maximize $h$ by setting $s=|q-t|$ with $q=\sqrt{1-a}$, $t=\sqrt b$. The even extension $h(|x|)$ has second derivative at most $16/9$ on $[-1,1]$. Also $|h'(q)|=(8/3)q(1-q^{2/3})\le(8/3)a$. Taylor from $q$ and maximization of $(8/3)at-(u-v_0)t^2$ give exactly the preliminary estimate at line 155. Without $s\le1$, take $b\to\infty$ at fixed $a$. At $b=a$ and $s=q-\sqrt a$ near $a=0$, $s^2-1=-2\sqrt{a(1-a)}$, and
$f(1+y)=2y^2/9-4y^3/81+O(y^4)$. The remainder after $v_0 b$ is $32a^{3/2}/81+O(a^2)$.

For (6) take $a=z,t=0$ for the lower bound. For the upper bound let $y=1-s$ and $e_0=1-q$. The reverse triangle inequality gives $t\ge|y-e_0|$. From $h'''(s)=(80/27)s^{-1/3}$ on $(0,1]$, with the endpoint by continuity,
\[
 h(s)-ut^2\le\tfrac89[y^2-(y-e_0)^2]-\tfrac{40}{81}y^3
 \le\tfrac{16}9ay-\tfrac{40}{81}y^3 .
\]
Maximize at $y=\sqrt{6a/5}$ on the enlarged half-line. The result is $(32/27)\sqrt{6/5}\,a^{3/2}<(4/3)a^{3/2}$. Lemma 3 separately bounds $v\le1/3$, with equality when $z=1$ for all $u$, using $J(1)$. This proves (6).

### Theorem 3, freezing and compactness

At positive density let $r_p(x)=2P_p(x,x)/\rho(x)$, of zone mean one. With $A_p\le\min(1,\operatorname{Tr}A_p)P_p$, rearrangement of $r_p$ gives $a\le\bar a$. This argument uses only a mass at most $n$ and the bound one on the multiplier. A measurable expression for the top integral is $\int_0^\infty\min(\min(n,1),m1_{r_p>t})\,dt$. Thus $\min(n,1)\le\bar a\le\min(Mn,1)$ for finite $M$ and the Lipschitz constant in $n$ is at most $M$. At vacuum set the hole price to zero.

For fixed $a$, $t>q$ never improves on $t=q$ in the maximization, since $h(0)$ is maximal on the lower branch and $u\ge0$. Write $t=qz$, $0\le z\le1$. The optimized quotient is continuous for $a>0$ at finite $u$. It extends by zero at $a=0$ by (6) and the nonnegative candidate $J(a)/a$. This proves measurability by compact optimization. It also proves the needed uniform continuity in the upper limit $\bar a$, even as $u$ grows. In detail, a maximizing $t$ satisfies $ut^2\le1/3$ since the value is nonnegative. Thus $h(q-t)\to h(q)$ uniformly as $u\to\infty$, and the maximum divided by $a$ converges uniformly to $J(a)/a$ for $a$ bounded away from zero. Use (6) for small $a$. Compactify $u$ by $1/u$ and maximize the continuous extension over $0\le a\le\bar a$.

For a given $n$ the upper branch uses $u\ge w$ and $\theta K\rho_B^{5/3}$, the lower branch uses the defining supremum for $v$, and vacuum uses the stated Young bound. The kinetic inequality and (1) then give $\Delta E\ge2(F_B-F_A)$. No optimizing $\theta,u$ need be attained jointly or selected measurably in $n$. The fallback infimum refers to actual choices or a pointwise supremum of valid lower bounds. The coefficient 2 is essential.

Freeze at the right end with fixed $\theta,u$ and the right-end occupied price. Convex combinations of feasible densities show convexity of the lower filling and concavity of the upper filling, even with unattained infima. Their difference vanishes at zero, so its quotient is nondecreasing. Decreasing $n$ from the freeze point can only reduce the occupied price. This proves both interval tests. At zero the quotient tends to the difference of the **essential** edges. For example every empty trial average is above the bottom edge, and a finite-kinetic trial near that edge can be scaled down to any smaller mass. Such trials follow from measurable spectral selection, or from a countable dense family of compressed smooth test vectors localized to positive-measure sets with bounded kinetic norms. The occupied argument reverses inequalities. At $\theta=1$ use dense form trials even for an edge in continuous spectrum. A single lowered empty level on a zone null set changes the literal pointwise edge without changing any filling, disproving the literal equality “over all k” if it means the pointwise infimum.

For (i), (6) bounds the frozen potential by $(4/3)\sup d\sqrt{Mn_2}$, so strict separation buys the first interval. At a positive $n$ use the particular strict prices from (ii). For fixed prices the fillings are continuous in the interior by convexity or concavity and finiteness. The empty filling extends beyond $N$ by finite-energy trials. The occupied endpoint is continuous because the occupied operator is uniformly bounded under (S), and missing mass can be filled from the remaining capacity. The frozen-price perturbation changes the upper filling by at most the mass times the uniform norm perturbation. The preceding uniform continuity and Lipschitz estimate therefore give a passing interval containing $n$ in its relative interior. A finite subcover of the remaining compact interval suffices. Neither nonstrict continuity alone nor merely testing finitely many isolated $n$ proves the result.

### No-cover example and large supercells

Line 174 works. The lower bound on $U_\theta$ and continuity ensure a minimizer $\theta_*>0$. A large uniform shift on the other modes puts all their penalized energies above $3d$, even if $\theta_*=1$. The specified $H$ differs from $T$ by a bounded measurable field up to the constant reference adjustment. The empty price leaves precisely $3d\sqrt y$ on the $q$ band, while $\bar a=n$. The uniform coordinate gives $F_B=2dn^{3/2}$ and (6) gives $F_A\le(4/3)dn^{3/2}$. For any alternative, even spatially nonconstant $u$, testing with the plane wave costs at least the constant potential $U(\theta)$. Positive-measure neighbourhoods of the face centre take the Rayleigh quotient arbitrarily close to or below the displayed nonpositive edge bound. The constant occupied trial costs at least $d J(n_2)/n_2>0$. No first interval passes. A finite cover extending to zero would need one. This refutes necessity of that finite test, not its sufficiency.

For index $J=L^3$ take one hole per **supercell**, mass $1/J$ per primitive cell, eventually admissible for $N>0$. The definition with the full folded zone now gives $\bar a=1$ wherever $\rho>0$. By $v(u,1)=1/3$, decreasing the empty potential to $U_{\theta_J}$ improves the test with no occupied cost. The two resulting operators are folds of primitive operators. Fix any two primitive trials $C_Q,C_P$ of positive masses $b,a$ and finite kinetic energy in the two ranges. Their folds have masses $Jb,Ja$. Scale by $1/(Jb),1/(Ja)$, contractions for all large $J$. Passing the test gives
\[
 \frac{m\operatorname{Tr}(H-\theta_J T-U_{\theta_J})C_Q}{b}
 \ge \frac{m\operatorname{Tr}(H+d/3)C_P}{a}.
\]
The uniform lower bound on $U_{\theta_J}$ excludes $\theta_J\to0$ using just one fixed pair. Choose a single convergent subsequence with limit in $(0,1]$. Bounded convergence for $U$ and finite kinetic energy pass the same inequality to the limit for **every** fixed pair. Taking infimum and supremum yields ordered essential edges, possibly equal, hence a common $\nu$ satisfying (2) a.e. This $\nu$ need not be the original threshold. The two sides of (2) also put the occupied levels below it and the empty levels above it a.e. Indeed the occupied penalty is strictly positive on each nonzero occupied vector a.e. in the fibres, by vanishing of all occupied amplitudes on vacuum. The empty penalty has a positive lower bound from the two estimates on $U$. No pointwise conclusion on exceptional fibres follows.

Conversely (2) folds, and $u=w$, $v\le1/3$ give $F_B\ge\nu n$, $F_A\le\nu n$ in the chosen cell units for every mass. A single fixed positive mass is weaker. For example keep the constant occupied band at zero, put one empty plane-wave band at a small positive level below $d/3$ on a zone fraction $\varepsilon$, and raise its other levels and all other empty modes by a sufficiently large bounded shift of $T$. Then (2) is impossible for any share. For fixed $\theta<1$ the bad penalized band has a finite lower bound and capacity $\varepsilon$. At a prescribed mass $n>\varepsilon$ the high part can force the lower filling above $nd/3$. This also illustrates why the vanishing per-cell mass in the converse is essential. Neither the single-period test nor the converse grants a new spin result for Theorem 3.

## 4. Other proved checks, §§1–4, 7–9

### Regularity, admissibility and the word “min”

With finite mean particle number initially $\rho\in L^1$. The periodic Coulomb kernel without the constant mode belongs to $L^2$ by $\sum_{G\ne0}|G|^{-4}<\infty$, so the Hartree field is in $L^2$. Also $\rho^{1/3}\in L^3$. Multiplication by these potentials is infinitesimally operator bounded relative to $T_p$ in three dimensions, by $H^2$ interpolation into $L^\infty$ and boundedness of the zone. The analogous form estimate follows from $H^1$ interpolation into $L^4$. Thus the operators have common $H^2$ domain, uniform lower form bound $T_p/2-C$ and compact resolvent. Bounded measurable $V_p$ needs no locality. Under (S) min–max bounds occupied ranks uniformly, and the graph estimate bounds occupied eigenfunctions uniformly in $H^2$. This gives a continuous bounded density by Sobolev embedding and averaging, hence bounded potential fields. In particular $\rho>0$ everywhere on the compact cell does imply a positive minimum. The condition $M<\infty$ matters if that is relaxed.

For a finite-kinetic state the column estimate below gives $\rho_\gamma\in L^3$, enough for all exchange and Hartree terms. For a finite-kinetic reference, $P\gamma P\le P$ and the column triangle bound on gradients for $Q\sqrt\gamma=\sqrt\gamma-P\sqrt\gamma$ also give finite kinetic energies of the blocks. Travelling Bloch phases are included when differentiating.

Even for a failed test the use of a minimum at a fixed period can be justified directly. Lemma 4 and Young absorb any prescribed small fraction of the kinetic energy in the exchange term at fixed mass. A minimizing sequence has bounded kinetic energy. Extract a weak-star subsequence of the bounded operator fields against integrable trace-class fields (equivalently use countably many matrix entries and positivity). The positive contraction constraints persist. Uniform spatial Fourier tail mass is $O(R^{-2})$ outside $|G|\le R$, so trace is preserved, kinetic energy is lower semicontinuous, and bounded measurable $V$ passes to the limit by finite-mode truncation and Cauchy–Schwarz on the tails. The same holds for bounded density tests. The square roots of the densities are bounded in $H^1$, hence precompact in $L^p$ for $p<6$. This identifies the limiting density and gives strong $L^{4/3}$ and $L^2$ convergence of the densities. Exchange and Hartree pass to the limit. No compactness in the zone coordinate was presumed. Alternatively all the inequalities can first be read with an infimum. A minimum over arbitrary sizes does not follow from fixed-period compactness alone, but Theorem 1 provides the common attaining state when its test holds.

### Lemmas 1 to 3

The Hartree difference is its first variation plus $D(\delta,\delta)/2$. The exchange difference after removing the derivative is $-c[\rho_\gamma^{4/3}-(4/3)\rho^{1/3}\rho_\gamma+\rho^{4/3}/3]$. This formula works at zero. The linear part is $2m\operatorname{Tr}H(\gamma-P)$, giving the two diagonal terms of (1) and, without invariance, $4\operatorname{Re}m\operatorname{Tr}[(QHP)^*X]$. Positivity of $A,B$ follows from the contraction inequalities. The mean of $\operatorname{Tr}(B-A)$ vanishes. A competitor empty on one zone half and filling two bands on the other against rank one shows why the fibre traces need not agree.

For Lemma 2 take the columns of $\sqrt\gamma$ with the factor $\sqrt2$ and project by $P,Q$ on the left. Squared norms over column and zone indices are $\rho-\rho_A,\rho_B$, and the squared norm of the sum is $\rho_\gamma$. Triangle and reverse triangle give exactly the two endpoints. In vacuum $A\le P$ forces the first family to vanish.

For Lemma 3, $h'(s)=(8/3)(s^{5/3}-s)$. On the increasing branch take $s\le1+t$. The difference $v_0t^2+t^{8/3}-h(1+t)$ and its derivative vanish at zero. Its second derivative is $(40/9)[1+t^{2/3}-(1+t)^{2/3}]\ge0$. On the decreasing branch $t>q=\sqrt{1-a}$ gives $v_0t^2+a/3\ge1/3$. For $t\le q$, put $s=q-t$ at the worst endpoint. Subtraction leaves
\[
 5t^2/9-2st/3+s^2-s^{8/3},\qquad 0\le t\le1-s .
\]
The unconstrained minimum at $3s/5$ is nonnegative for $s\le5/8$ since $(5/8)^{2/3}<4/5$. Otherwise minimize at $1-s$ and apply $h(s)\le v_0(1-s)^2$. Equality at total depletion $a=1,b=0$ forces the $1/3$. The small and large $t$ limits of the upper endpoint force $8/9$ and 1 in the corresponding terms.

### Theorems 1 and 2

The definition of $w$ gives the upper-branch payment $U_\theta\rho_B+\theta K\rho_B^{5/3}$. On the lower branch Lemma 3 and $U_\theta\ge v_0 d$ suffice with the extra $d\rho_A/3$. In vacuum maximize $cz-\theta Kz^2$ for $z=\rho_B^{1/3}$. After the kinetic bound, the two compressed traces of (2) have factor 2 and the discarded Hartree term has the right sign. This proves Theorem 1, including $\theta=1$ by forms. Folding the primitive operator means using the same periodic external operator in the larger cell. The Hartree potential of a repeated density is unchanged since its extra Fourier coefficients vanish. The spin kinetic coefficient is $2^{2/3}K$ for a single spin, the exchange coefficient $2^{1/3}c$ and the reference density $\rho/2$. Thus $\sigma$, $U_\theta$ and $d/3$ are unchanged. Only the total number enters. The corollary and its limitation were proved in section 1 of this report.

For Theorem 2, $a\le Mn=\eta^2$. On the decreasing branch $1-s\le a+t$, and $2at\le\eta b+a^2/\eta\le\eta b+\eta a$ for $n>0$. Together with the upper branch this gives precisely the loss at line 139. For $u=\sqrt{\rho_B}$ the derivative of the column norm is bounded by the norm of the differentiated columns, using $e^{ipx}$ on each fibre before differentiating. Hence $\int|\nabla u|^2\le2T_B$. With orthonormal plane-wave coefficients $u_G$, Fourier interpolation gives
\[
 \|u\|_4\le\Omega^{-1/4}\|u_G\|_{\ell^{4/3}}
 \le\Omega^{-1/4} S^{1/4}
 \left(\sum(1+|G|^2)|u_G|^2\right)^{1/2}.
\]
Consequently
\[
 \int\rho_B^{4/3}\le(2n)^{2/3}(S/\Omega)^{1/3}(2n+2T_B)^{2/3}.
\]
Writing $\mathcal E$ as on line 139, $T_B\le\mathcal E+2\beta n$ and $2n\le\mathcal E/\kappa$ give the stated $Ln^{1/3}\mathcal E$ with exactly the printed $L$. In Theorems 5–6 this uses $E_B,g_Q$ instead. After charging the main $v_0 d$ to the empty operator, the integrated linear errors are at most $2n v_0cR(2\eta+\eta^2)$. Both inequalities in (4) follow for small enough $n$ and imply strictness. The distance bounds are Cauchy–Schwarz against $P$ and $m\operatorname{Tr}(\gamma-P)^2\le m\operatorname{Tr}(\gamma+P-2P\gamma)=2n$. For $N=0$ the only state is zero and the radius formula involving $1/\sqrt N$ is unnecessary.

### Residual and replacement density

In Theorem 4, $\tau/2$ on each side leaves $2\tau n$. Then
\[
 2\tau n-4r\xi\ge2\tau(\xi-r/\tau)^2-2r^2/\tau .
\]
Theorem 3 with $G\ge\tau n$ gives exactly the same spare. With half the pair spare the error doubles. The Ritz and residual formulas require measurable admissible reference spaces and the compressions on the stated domains. The upper bound on $PHP$ already supplies a uniform kinetic form bound there via $H\ge T/2-C$. A pointwise operator-domain hypothesis does not by itself give $r<\infty$. For instance on zone sets of weights proportional to $j^{-2}$ tilt a constant occupied mode towards mode $(j,0,0)$ by $1/(100j)$, set the desired $H$ diagonal with the constant at zero and the other levels $T+100$, and offset the bounded reference fields. The densities are uniformly bounded. Both compressed signs have ample room with $\nu=5,\theta=1/5$ on the unit cube, while the residual norm grows like $j$. With infinite residual the lower estimate is vacuous.

The two diagonal tests with $H[s]$ change by at most $\|W\|_\infty$, plus the respective positive parts of any penalty increases from $s$ to $\rho_P$. The triangle inequality in the mean-square Hilbert–Schmidt space and
$m\|QWP\|_{\rm HS}^2\le m\operatorname{Tr}PW^2P=\frac12\int\rho_P W^2$
give the stated error. Bounds by short Fourier sums may be useful computationally. They are not mathematical hypotheses of these inequalities.

### Response, correlation and gradients

Let $B_d$ map the real transition coordinates to $\delta_1$ and let $A_d$ be the positive form matrix with $\langle x,A_dx\rangle/2=W$. In that normalization $-\chi_0=B_d A_d^{-1} B_d^*$, and the density contribution is $-\langle B_dx,\mathcal K B_dx\rangle/2$ with the printed $\mathcal K$. Positivity is tested by the top of $A_d^{-1/2}B_d^*\mathcal K B_d A_d^{-1/2}$, or by the corresponding symmetrized density operator on the response support. The raw product in lines 218 and 232 need not be self-adjoint. Its nonzero eigenvalues give the same test in the finite model, but Loewner order on that raw product is generally meaningless. In infinite dimension use the compactness or a uniform spectral margin discussed above. The Hartree term can only help. The pointwise upper price can lose through several steps, and a discrepancy in two estimates does not by itself identify which step is solely responsible.

For constant $c'\ge0$ the sufficient curvature condition in §9 says $F(r)=f(r)+c'r^{4/3}$ is convex on $(0,\infty)$. Continuity to zero extends the tangent inequality for positive reference densities, exactly (5). At zero require a finite supporting slope $p_0$ for $F$. The example $-cr^{4/3}-\sqrt r$ passes the one-sided curvature test with $c'=c$, but its right secant slopes at zero tend to $-\infty$. This confirms the warning. For variable $c'(x)$ require (5) for all targets at that reference point. A curvature measurement at just the reference density is insufficient.

Use a bounded measurable nonnegative majorant (increase it to a positive constant if needed to avoid division by zero), and the true bounded reference derivative, or the supporting slope. Use this majorant in **all** loss conditions, including (8) and (10), and suprema in scalar error constants. In particular (5) alone does not identify the actual Hessian with the majorant test. For the §8 replacement-density estimate recompute $W$ with $f^{\prime}(\rho_P)-f^{\prime}(s)$ as the local term and compare the revised penalties. The spin scaling follows for $\frac12\sum f(2\rho_\sigma)$ only with the corresponding functional assumption. Arbitrary spin dependence is undetermined. A lower tangent bound does not imply that $f(\rho_\gamma)$ is integrable from above for every state. For example $f(r)=r^4$ satisfies the lower inequality but a normalized orbital behaving like $|x|^{-0.45}$ near a point with smooth cutoff is in $H^1$ and has nonintegrable fourth power of its density. Use extended positive energies or impose appropriate upper growth, e.g. $O(1+r^3)$. The lower-bound arguments survive. A general gradient functional requires its own estimates. In particular a term $+\int|\nabla\rho|^2$ has a constant quadratic gradient coefficient, so singularity of that coefficient is not a universal property of GGA.

## 5. Tested in floats, independent adversarial search

I wrote standard-library Python searches in the working directory. NumPy was unavailable. These are finite analogues and diagnostic tests, with no error enclosures. I optimized the **energy difference or the error bound itself**, allowing changes of fibre trace. The exact arithmetic in sections 1 and 2 of this report is separate.

### Model and reproducible search specification

Two sites of counting measure one, two fibres of weights $w,1-w$, one occupied orbital per fibre. At the first fibre take $u=(\sqrt p,\sqrt{1-p})$, $v=(-\sqrt{1-p},\sqrt p)$ and interchange $p,1-p$ at the second. Unless specified, $p=w=1/2$. Either $w=1/2$ or $p=1/2$, so the reference site densities are $(1,1)$. In vacuum runs both fibres have $u=(1,0),v=(0,1)$, giving $(2,0)$. I prescribe the two diagonal levels $(P_j,Q_j)$ of $H$ in that basis, with real off-diagonal $r,-r$ in residual runs. One can always set $V$ by subtracting $T$ and the reference density fields. The Hartree remainder is $Jd_x^2$ for a site density change $(d_x,-d_x)$, with $J=0$ except in the Hartree runs. This is a positive semidefinite form. Spin runs interpret the two equal-weight blocks with identical $p=1/2$ as the two spin channels at one point, using separate exchange and only the total trace constraint.

For a block of weight $l$ parametrize $l\gamma$ in the $(u,v)$ basis by
\[
 \begin{pmatrix} l-a&x\\x&b\end{pmatrix},\qquad
 x=z\sqrt{\min((l-a)b,(l-b)a)},\quad -1\le z\le1 .
\]
The two determinants impose exactly the contraction constraint. All coefficients are real in this model, so taking the real part of any feasible complex state preserves the objective and feasibility. Choose $a_1,b_1$ independently in $[\max(0,n+w-1),\min(n,w)]$ and set $a_2=n-a_1,\ b_2=n-b_1$. This includes mixed states and pure rotations. If $p_j$ is the first-site occupied probability, put $d_j=-p_j a_j+(1-p_j)b_j-2\sqrt{p_j(1-p_j)}x_j$, $d_x=2\sum d_j$. The objective was
\[
 \frac{2\sum_j(Q_j b_j-P_j a_j+2r_jx_j)+Jd_x^2-\mathcal L+\text{offset}}{2n}.
\]
For the unit reference $\mathcal L=c[f(1+d_x)+f(1-d_x)]$. I evaluated $f(1+d)$ as $d^2[z^2+(2z+1)/3]/(z^2+z+1)^2$ with $z=(1+d)^{1/3}$ to avoid cancellation. For spin sum the losses with weights $l$, arguments $1+2d_j/l$ and $1+2(b_j-a_j-d_j)/l$. In vacuum use $2c2^{1/3}[f(1-n)+n^{4/3}]$. Offsets were zero unless testing a lower bound.

I used differential evolution with random seed 83877, three restarts, 34 random and 12 boundary or half-mass seeds per restart, 90 generations. The five coordinates in the unit box encode $n=n_{\max}10^{-7s}$, two independent mass fractions in the allowed intervals and two rescaled $z$ values. For each member draw three distinct population members, mutate by the first plus 0.73 times the difference of the others, clip, cross each coordinate with probability 0.81 with one forced, and retain improvements. Boundary seeds had both mass fractions $w$ and all four sign pairs, at $n/n_{\max}=1,10^{-7},1/2$. Global runs used $n_{\max}=1$. Programs took seconds per run. No finite search establishes a universal sign.

**Handling the kinetic hypotheses.** I did not assume the continuum bound for a finite mesh. Put $K=K_{\rm weak}$ and $T=K2^{2/3}I$ in the two-site models. Every contraction has each doubled site density at most 2, so $K\sum\rho^{5/3}\le2m\operatorname{Tr}T\gamma$ exactly. The corresponding single-spin inequality follows by scaling. Use $\theta=c/(2K2^{1/3})$. The Young upper price including $\theta T$ is $B_0=v_0c+c2^{1/3}$ at the unit reference. Put $A_0=B_0+c/3=1.833208673\ldots$. For local tests use the direct finite substitute $\sum\rho_B^{4/3}\le(2n)^{4/3}$, hence $L=2^{1/3}/g_Q$ or $2^{1/3}/\kappa$ in the corresponding lower-bound step. The finite model does not implement continuum Fourier or Sobolev constants.

### Best objectives found

| Test | Data and margins used | Smallest objective found, approximately |
|---|---|---:|
| Theorem 1 | $p=.81$, levels $(0,A_0),(-.15,A_0+.25)$ | 1.40565 |
| Theorem 1 spin | both $(0,A_0)$ | 1.17671 |
| Corollary | first empty level lowered to $1.4290073842-.35$, otherwise first row, offset .35 | 1.15976 |
| Theorem 3 | $w=1/64$, occupied 0, empty $B_0+c/4,\ B_0+c/2$ | 1.29582 |
| Theorem 4 | $p=.75$, both $(0,A_0+12)$, $r=.06$, $\tau=12$ | 1.83352 |
| Theorem 3 with residual | add 4 to both empty levels of the Theorem 3 row, $r=.1,\tau=4$ | 1.33594 |
| Theorem 2 | both $(0,v_0c+.031)$, $\nu=.001,\ n_{\max}=1.34041\,10^{-5}$ | .03100 |
| Theorem 5 | $(0,.45),(-.5,.8)$, $F_0=.98193948$, $n_{\max}=3.95029\,10^{-7}$ | .00974889 |
| Theorem 5 residual | same, $\tau'\simeq.000608805$, $r=.2\tau'\sqrt{n_{\max}}$ | .00963064 |
| Theorem 5 spin | both $(0,.7)$, $F_0=.9378524$, $n_s=2n\le3.96842\,10^{-5}$ | .0435033 |
| Theorem 6 | both $(0,.06)$, $J=4c/9-.499(.06)$, $n_{\max}=10^{-5}$ | .000118167 |
| Same, search to $n=1$ | outside the local guarantee, best $n\simeq.3523$ | **−.0367723** |
| Theorem 7 | $p=.85$, both $(0,v_0c+1.354c)$, $e=h=1$ | 1.21135 |
| Theorem 7 interior | $p=.77$, same levels, $e=h=.8$ | 1.16240 |
| Theorem 7 vacuum | both $(0,1.354c2^{1/3})$, $e=h=1$ | .0192309 |
| Theorems 1 and 3 vacuum | both $(0,4c2^{1/3}/3)$ | **0** at $n=1$ |

For the corollary the first level before subtracting .35 used the lower estimate on $\theta T+U_\theta+c/3$ obtained at $t=5/8$ in $w(\sigma)$. At $\nu=c/3$ the true offset is at least .35, so the search tested a slightly stronger bound. For Theorem 3, $n\le1/32$ gives $v\le(4/3)\sqrt{1/32}<1/4$. Above this mass at most half the particles get the low price, giving an average at least $3c/8$ after the empty charge, versus at most $c/3$ on holes. Residual offsets used $2r^2/\tau$ or $2r^2/\tau'$. In Theorem 2 the chosen cap leaves about .00308 in the second inequality of (4). For Theorem 5 take $\nu=.001$, and $U_j=Q_j-P_j$, so $F_0=v_0 c\,m(1/U_j)$ in the uniform-orbital examples. The local caps used 0.8 times the first zero of $(1-\mu F_0)g-c(2n)^{1/3}-v_0 c(\sqrt n+n)$ with $g=.45$ or $.7$, replacing $n$ by $n_s$ in spin. The first inequality holds at those caps.

For Theorem 6, $\Lambda_H=2(4c/9-J)/.06=.998$ by the exact rank-one density map, while $\Lambda=v_0 c/.06>10$. The search window is a probe of local behavior, not a claimed radius from the continuum estimate. For Theorem 7 the flat levels give linear layers up to site capacity, infinite above. At unit density choose $\nu_e=Q-c/e,\ \nu_h=.354c/h$, using $\alpha=8/9,\lambda=1$, $g_\alpha(t)\le t^{4/3}$ and the proved hole bound. This makes (D) tight. In vacuum the particle layer on the empty site uses $c2^{1/3}$ per unit, the hole layer on the occupied site $.354c2^{1/3}$, and $QUQ=0$. For the last row the true vacuum Young price including $\theta T$ equals $c2^{1/3}$. Exact equality at complete transfer illustrates why strict global claims would be dangerous.

### Searches designed to break the hypotheses

* With both levels $(0,.2)$ and no Hartree, the best near-zero ratio was $-.456497$. Ignoring the residual in the Theorem 4 run gave a ratio about $-365.64$ at $n=10^{-7}$. Using only the crude particle-layer test in the vacuum model with gap $c2^{1/3}$ gave $-.310175$ at full transfer.
* I also optimized a four-site fold with two cells and two orbitals per cell, all four normalized sign-pattern vectors of the two-by-two Hadamard product. Occupied patterns are constant within each cell, empty ones alternate there. Levels are $(0,1.5)$ and $(-(1.5-b),b)$. I independently rotated the occupied and empty two-frames and mixed corresponding vectors by principal angles with squared sines $nt,n(1-t)$. Differential evolution over the two frame angles, $t$ and log mass used 80 candidates, 160 generations and $n\le10^{-5}$. At $b=.6$ pair weights $.6,1.5$ give $F_0=v_0c(1/.6+1/1.5)/2<1$ and the smallest ratio was $.271752$. At $b=.1$ the two direct gaps still equal 1.5, but the ratio fell to $-.228248$. Rotating the first occupied pattern towards the second empty one gives the exact small-angle limit $b-v_0c/2$. This identifies the missing cross-fibre constraint.
* I did not exhaust larger ranks, all possible external potentials, complex folded frames, or all Hartree kernels. These searches support the algebra only in the specified models.

## 6. Consistency of the headline and the numerical conclusions

**What the reported floats support.** I compared the text with the printed rows, without recomputing the crystal tables. The headline should say “signs or bounds found in the indicated finite searches.” The word “holds” in an infinite-basis answer is too strong if applied to actual crystals from these data. No proof of self-consistency, occupations, uniform positivity of the density or control of $M$, zone tails, spatial quadrature, omitted modes or eigenvalue errors is supplied for these runs. A test against the continuum kinetic inequality also needs an argument for whatever finite-zone rule is used. A mesh containing the zero momentum mode need not satisfy the continuum inequality for arbitrary contractions on that mesh. The local and global distinctions in lines 16 and 416 are correct.

| Headline row | What can be read off §§6 and 15 |
|---|---|
| Theorem 2 | He +.861 at 30 Ry, Ar +.303 at 20, diamond −.343 at 25, Si −.350 at 10 or −.360 at 16. The table mixes choices. These are sampled edge differences. |
| Theorem 5, primitive | The displayed largest upper endpoints across runs are .257, .385, .548, .742. The first three fit the rounded-up headline. The Si bound “$\le.74$” does not enclose .742. It works as a loose report for either 10 Ry run if labelled. |
| Theorem 5, larger cells | The He figure .324 does not justify “$\le.32$”. Use .324 as reported or round upward to .33. The other displayed upper values .417, .787 and 1.345 support the stated low-precision bounds. Only the tested grid pairs are covered. The Si upper estimate above one leaves the test open. |
| Theorem 3 | He +.078 at 30 Ry, +.092 at 20 on the coarser grid, −.222 with the weaker constant at 20. Ar −.315 at 15 Ry, better quoted verbatim than −.31. The diamond and Si blanks are not failures. Theorem 3 is an integrated filling test, not the weighted transition test of the preceding row. |
| Theorem 7 | The two He 20 Ry runs have upper estimates below one. At 30 Ry the selected pair has lower estimate 1.003. Other levels remain open. For Ar the displayed dual failures are for the selected parameters, with the scan-wide lower estimate only .17. For diamond and Si say “failed at the tested parameters.” |
| Theorem 1 | The negatives −.161, −.407, −1.419, −.961 agree to reporting precision with particular rows. Finite searches over $\theta$ are not a proof that no choice works. The theorem itself covers all supercells and collinear spin. |

**Specific inference checks.**

1. Lines 182 and 204–206 require an actual first-interval argument. On a fixed finite weighted mesh the quotient is constant before the first capacities are exhausted, so $10^{-9}N$ works **if** it is below both relevant capacities. This is plausible on the stated regular grids. Extra zero-weight points do not enter a filling. Without that check a positive small-mass quotient need not give a positive limiting one. A negative frozen test can be inconclusive for the unfrozen test. A finite list of sampled $G$ values gives no lower bound on its infimum by taking their minimum. To certify the Ar number one needs interval lower bounds for $G$ including the first interval, valid prices and controlled discretization errors. For instance on $[l,r]$ a negative proved lower bound $b$ for the frozen quotient gives $G(n)\ge rb$, not in general $lb$. Thus “min E ≥ E(P) − 1.17 Ry” is at most a reported numerical estimate on the available evidence. Comparing a width in another model supplies no missing error control. “Depends on the imported constant” is accurate for the reported §5 success compared with the particular weaker run. It does not exclude another search, a better proved constant, or the independent §13 route.
2. Line 208 is monotone only for nested samples of the **same fixed** operators and pointwise edge extrema. New self-consistent densities, new weights or nonnested meshes need not preserve the sign of the change. Even a measurable diagonal band with a low value at a coarse point omitted by a finer rule disproves unrestricted monotonicity. The convergence expectations and size estimates in §§6–7 are heuristics. Lines 226–234 establish no diamond certificate. A second variation at the same discretization can diagnose slack. It cannot apportion the entire loss to one step. The proof of Theorem 6 supplies a local remainder control, with its own hypotheses, not the literal general cubic statement in item 3.
3. Sections 9 and 15 distinguish some sampled and global questions correctly, but a finite $r_s$ table does not imply a uniform supporting inequality for every target density, nor does a limit of the curvature at one end give the missing global estimates. “All three fits ... in the class” at line 267 conflicts with the reported PZ81 jump at line 269. A nonzero jump would violate the stated continuity hypothesis. Matching the values alone may still leave a derivative problem. The claimed limits, jump size, agreement to .013 and effects on crystals have not been independently checked.
4. At lines 420–441 “best” means the best weight found for that objective, unless optimality is proved. The gap between the two bounds prevents an exact optimum claim. A positive simple-weight margin can be converted into $F_0<1$ by rescaling if uniform slack relative to $U$ is known, immediate for finitely many bounded arrays. Direct-gap and indirect-gap comparisons can differ as stated. Only two simple weight columns are shown, so the claim about three in line 437 is not fully documented here. The quoted radii concern specific runs. Theorem 2 and Theorem 5 radii for He in §§4 and 15 even refer to different cutoffs. A mesh value for the response at $m=2$ need not bound a different $m=4$ run. In line 462 distinguish the best weighted upper bound in (7) from the optimum in (8). A lower estimate .693 and an upper estimate .702 at 10 Ry do not say that .69 is attained. The comparison with .422 is consistent with slack in a sufficient weighted estimate. The dual derivation and scope of its weight class are absent.
5. At lines 464–472 a grid experiment can address commensurate shifts of its discrete data. It cannot cover every continuous source point even for those shifts. “And no others” can refer only to the scope of the computation. At lines 487–493, (D) does imply an unspent test (7a) since the two subtracted operators are nonnegative. Its weight has (7b) equal to $8/(9\alpha)$. Therefore a valid same-class dual lower bound $b$ excludes $\alpha>8/(9b)$. From the printed .483 and .693 these cutoffs are approximately 1.8404 and 1.2827, so the rounded strict thresholds 1.84 and 1.28 require extra precision or outward rounding. More importantly this does not close the gaps between the five tested scalar values or between level pairs. The example in section 2 of this report prevents a general monotone hole-share interpolation. Establishing failures for **every** pair would require a separate bound over that range. A failure with $\lambda=1$ between all pairs excludes just that test.
6. The numerical helper in the supplied inequality program maximizes over grids and interpolates. A sampled maximum is normally a lower estimate of a required supremum. Adding a fixed small padding is not an enclosure without an error argument. I did not assume this particular helper produced all the tables. The program also uses an explicit number-excess correction in tests with unequal traces, which is appropriate for such diagnostic trials.
7. Line 497 correctly permits nonlocal bounded pseudopotentials in this model. The proof also uses the specific three-dimensional kinetic operator, the density relation, the exchange bound, positive Coulomb form, zone measure and the individual theorem hypotheses. The claim about the weaker local gap test on line 513 holds on common background assumptions if the other test indeed additionally charges the occupied penalty. The full hypotheses in the comparison table are not ordered, since the potential classes and regularity requirements differ. For admissible states mean trace norm and the mass criterion do give the same local topology, by bounding the diagonal blocks by $2n$ in mean trace norm and the two off-diagonal ones by $2\sqrt{Nn}$ together. The independent proof was unavailable. The count of one counterexample at line 510 fits the column headed §§2–9. The whole note also contains §14.

## 7. Imported facts, conditional deductions and limits of this audit

**The one numerical input that changes a theorem test.** I did not consult either paper. For the larger constant I need the following two assertions, in these conventions.

* From the result attributed to Frank, Gontier and Lewin, the spinless periodic trace inequality at power 1 in dimension 3 for $-\Delta-W$, for bounded nonnegative periodic multiplication $W$ and every relevant lattice,
\[
 m\operatorname{Tr}(-\Delta_p-W)_-\le L_{1,3}\int_{\rm cell}W^{5/2}.
\]
Here $-\Delta_p$ has symbol $|G+p|^2$. If the theorem is per volume, **both sides** are divided by $\Omega$. The bare zone mean of the fibre trace is per cell. Only the upper estimate by the whole-space constant is required, not optimality or a reverse inequality. Without this transfer the whole-space estimate by itself does not establish the periodic strong test.
* From the result attributed to Frank, Hundertmark, Jex and Nam I need $L_{1,3}\le1.456 L^{\rm cl}_{1,3}$ with $L^{\rm cl}_{1,3}=1/(15\pi^2)$ for that spinless operator. It must be a valid upper bound and not an optimistic rounding. If wrong, the explicit $2.2350$ guarantee must be recomputed from an available upper bound. A separate imported dual theorem is unnecessary.

Indeed for $r=\rho_B/2$, testing the trace inequality with $0\le B\le1$ gives
\[
 m\operatorname{Tr}(-\Delta_p)B\ \ge\ \int(Wr-L_{1,3}W^{5/2}).
\]
Maximize pointwise at $W=(2r/(5L_{1,3}))^{2/3}$, first truncating if needed. With the proposed bound this gives $\frac35(6\pi^2)^{2/3}1.456^{-2/3}\int r^{5/3}$. Since $2T=-\Delta_p$ and $r=\rho_B/2$, this is precisely the printed $K$. If either input fails, Theorems 1, 3, 4 and the corollary retain the proved weak option. Margins computed with the stronger input would lose that justification. Theorems 2, 5, 6 and 7 do not need it.

**Other mathematical tools.** The method credited to Rumin requires no external constant here. The column splits prove the needed layer facts directly. The Hoffmann–Ostenhof step is the norm derivative inequality for the column field proved above, including the Bloch phase. The Fourier estimate needs inverse Hausdorff–Young from $\ell^{4/3}$ to $L^4$ with the printed normalization, obtained by interpolation between the triangle bound $\ell^1\to L^\infty$ of norm $\Omega^{-1/2}$ and Parseval. A change there would affect the radii and the Hartree error bound. The other background tools used here are ordinary spectral resolution and min–max, positivity and trace duality, Sobolev embedding and compactness on a fixed three-torus, and measure integration and selection as described in the proofs. Loss of these hypotheses in a different model could invalidate the regularity, density or compactness steps.

**What is believed or unverified.** I have no independent basis to certify the literature attributions, the novelty comparison or the independent proof. The small-exchange result attributed to Gontier, Lewin and Nazar would be needed for the historical claim about uniqueness in all supercells. The quoted Wang–Yang potential and projector estimates would be needed for the comparison at lines 281 and 293. The two Liu groups concern a converse or SCF descent, the Cancès and Chen groups a coercivity assumption, Anantharaman and Cancès existence, Ricaud and Gontier–Lewin symmetry breaking in other models, Prodan multiplicity, and Bordignon and coauthors a convex residual analogue. None of those claims enters the seven proofs here. A failure of one changes the corresponding comparison, and examples in different models do not establish necessity of each present assumption. No outside file, web source, missing section or omitted status text was used. I did not rerun the crystal floats in §§6, 7, 9 or 15, verify their dual optimizers, or decide a real crystal's ground state. The crystal trends remain numerical evidence only.
