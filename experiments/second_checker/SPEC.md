# Specification: a rigorous checker for the band gap and the energy of two model crystals

You get this file and some trial files (`*.xz`). Write a program that reads a trial file and decides two claims about a crystal: GAP
and ENERGY (section 2). A verdict PROVED must be a theorem: every rounding error, cut-off and discretisation has to be bounded (ball
or interval arithmetic, or exact integers). Floats may propose numbers; they may not decide anything.

You are free in the method. Section 4 gives theorems you may use, with proofs. Check them before you use them. Other bounds of your
own are welcome, and where a different method is practical we prefer it. **If you find a wrong or incomplete statement in this file,
that is a valuable result: write it down with the reason.**

## 1. The model

Units: lengths in bohr, energies in rydberg, so the kinetic energy is |p|^2. Parameters printed "Ha" are in hartree; 1 Ha = 2 Ry.
Every decimal number in this section is an exact decimal fraction.

### 1.1 Lattice
Face-centred cubic with cube edge a. Cell volume Omega = a^3/4. Put u = 2 pi/a. Reciprocal vectors are G = u m, where m = (m1, m2, m3) is
an integer vector with all three components even or all three odd. Lattice vectors are R = (a/2) j, j integer with even sum.
The Brillouin zone B is {k = u x : |x_i| <= 1, |x_1|+|x_2|+|x_3| <= 3/2}. <f> means the mean of f(k) over B.

### 1.2 The two crystals

| | argon | diamond |
|---|---|---|
| a | 10.04 | 3.566810 / 0.529177210903 (this quotient, exactly) |
| atoms in the cell | one, at 0 | two, at +t and -t, t = (a/8)(1,1,1) |
| ion charge Z (each atom) | 8 | 4 |
| electrons in the cell; pairs n | 8; n = 4 | 8; n = 4 |
| r_loc | 0.4 | 0.34883045 |
| C1, C2 (Ha) | -7.1, 0 | -8.51377110, 1.22843203 |
| s projectors | r_0 = 0.31738081; h_0 (Ha) = [[10.24948699, -2.16984522], [-2.16984522, 5.60251627]] | r_0 = 0.30455321; h_0 (Ha) = 9.52284179, one projector |
| p projectors | r_1 = 0.35161921; h_1 (Ha) = 4.97880101 for each of m = x, y, z | none |

### 1.3 Fourier conventions
e_G(x) = Omega^(-1/2) e^{iGx}. At the point k an orbital is e^{ikx} f(x), with f = sum_G f_G e_G periodic.
- A periodic potential is V(x) = sum_G V_G e^{iGx}; its matrix is <e_G, V e_G'> = V_{G-G'}.
- A density is rho(x) = Omega^(-1) sum_G rho_G e^{iGx}; so rho_G is the integral of rho e^{-iGx} over the cell, and rho_0 = 8.
- For a function p on R^3, p^(q) is the integral of p(x) e^{-iqx} over R^3.

### 1.4 The ion potential
**Local part**, one ion at 0, for G != 0, in Ry, with q = |G|, r = r_loc, and C1, C2 in Ha:

    V1_G = (2/Omega) exp(-q^2 r^2/2) [ -4 pi Z/q^2 + (2 pi)^{3/2} r^3 ( C1 + C2 (3 - q^2 r^2) ) ].

Argon: V_G = V1_G. Diamond: V_G = 2 cos(pi sigma/4) V1_G, sigma = m1+m2+m3. In both, **V_0 = 0**.

**Nonlocal part.** V_nl(k) = P(k) h P(k)*. The columns of P(k) belong to the projectors p_i at the atoms r_a:

    P(k)_{G,(a,i)} = Omega^{-1/2} e^{-iG.r_a} p_i^(G+k).

The phase has G, not G+k; the difference is one constant phase for each atom and cancels in V_nl. The functions are

    p_i(x) = c_i Y(x/|x|) |x|^{l+2(i-1)} exp(-|x|^2/(2 r_l^2)),   c_i > 0,   integral of p_i^2 = 1,

with Y real and of norm 1 on the sphere. Explicitly, with x = r_l^2 |q|^2 and up to the factor (-i)^l (it cancels in V_nl):

    s, i=1:  p^(q) = (4 pi)^{-1/2} pi^{5/4} 4 (2 r_0^3)^{1/2} e^{-x/2}
    s, i=2:  p^(q) = (4 pi)^{-1/2} pi^{5/4} 8 (2 r_0^3/15)^{1/2} (3 - x) e^{-x/2}
    p, m=x,y,z:  p^(q) = (3/(4 pi))^{1/2} q_m pi^{5/4} 8 (r_1^5/3)^{1/2} e^{-x/2}

**Signs matter**: both s functions have c_i > 0, and h_0 has a negative off-diagonal element. Changing the sign of one column gives
another operator.
- Argon: five columns s1, s2, px, py, pz; h = 2 diag(h_0, h_1, h_1, h_1) Ry. h is positive definite.
- Diamond: one column for each atom, h = 2 h_0 times the identity. Equivalent real columns are
  (2/Omega)^{1/2} F(G+k) cos(pi sigma/4) and (2/Omega)^{1/2} F(G+k) sin(pi sigma/4), F(q) = 8^{1/2} pi^{3/4} r_0^{3/2} exp(-r_0^2 |q|^2/2).

### 1.5 States and energy
A state is a measurable family gamma = (gamma_k), k in B, of self-adjoint operators on the periodic L^2 functions of the cell, with
0 <= gamma_k <= 1 and <Tr gamma_k> = n. gamma_k acts on orbitals without spin; spin is the factor 2 below. No state is excluded: all k, no basis
cut-off, metals allowed. Only the zone mean of the trace is fixed, not the trace at each k. The density is

    rho_G = 2 < sum_{G'} (gamma_k)_{G'+G, G'} >        (both spins; rho_0 = 2n = 8).

With h_G = 8 pi/(Omega |G|^2) for G != 0 the energy per cell, in Ry, is

    E(gamma) = 2 < Tr[ (|G+k|^2 + V_nl(k)) gamma_k ] >  +  sum_{G != 0} V_G conj(rho_G)  +  (1/2) sum_{G != 0} h_G |rho_G|^2,

and +infinity if the kinetic trace is infinite. **E is the infimum of E(gamma) over all states.** There is no exchange and no correlation.

Left out of E: the Ewald energy of the ions, and the finite G -> 0 remainder of the local potential. Both are constants. The Hartree
term has no G = 0 part. Do not add any of these.

## 2. The claims

### 2.1 The potentials of a file
A file gives an integer nq and real numbers s_G, |m|^2 <= nq (section 3); put s_G = 0 for larger G. Define

    w0_0 = 0;   w0_G = V_G + h_G s_G  for 0 < |m|^2 <= nq;   w0_G = V_G  for |m|^2 > nq,

with the exact V_G and h_G. w0 is real and obeys the symmetry rule of 3.4 and 4.10. v is a rounded and cut copy of it: v_G = 0 for G = 0 and for
|m|^2 > nq. For the others round **once for each star**: take the value w0_rep of w0 at the representative of the star (3.4; for argon the first member), put

    v_rep = 2^-56 floor(2^56 w0_rep + 1/2)        (nearest multiple of 2^-56, ties up),

and on the star v_m = v_rep (argon) or v_m = eps(m) v_rep (diamond, eps of 3.4). So v is real, v_{-G} = v_G, and v has the symmetry of w0 exactly.
Rounding each coefficient by itself is not enough: in a tie, members of one star with opposite signs could go to different absolute values, and 4.10 would fail for v.
If you know w0_rep only as an interval, round its midpoint and prove |v_rep - w0_rep| <= 2^-56.

Class (W) is
the set of all potentials w with w_{-G} = conj(w_G), w_0 = 0, |w_G - w0_G| <= 2^-56 for 0 < |m|^2 <= nq, and, for each larger G, w_G = w0_G or w_G = 0. Both
w0 and v are in (W). You may take another v if it is made in the same way from one real number for each star, is 0 where the v above is 0 by rule (G = 0, |m|^2 > nq,
and the stars of diamond that must have the integer 0), and is at most 2^-56 away from w0. It is in (W) too, and everything below holds for it. Other members of (W) need not have the symmetry. For w in (W)

    H_w(k) = |G+k|^2 + w + V_nl(k)       (V_nl exact, infinite matrix),   eigenvalues lambda_1(k) <= lambda_2(k) <= ...

### 2.2 GAP
Input: a file and a number beta'. Claim: **lambda_{n+1}(H_w(k)) = lambda_5 >= beta' for every k in B and every w in (W).**
Only the density s in the file matters for GAP. The claim may be false for some of the inputs; then PROVED is an error.

### 2.3 ENERGY
Input: a file, and beta' for which GAP is PROVED. Output: two rational numbers with lower <= E <= upper. The trial orbitals of the file
serve both ends. The narrower the better; a correct wide interval is better than a narrow one with a gap in its proof.
GAP is used only as hypothesis (H1) of 4.3. If another program proves it, take it as an assumption about this file and this beta', and say so in the output (section 5).
The steps of ENERGY are listed in 4.15.

### 2.4 Inputs

| file | beta' (Ry) |
|---|---|
| argon-a.xz | 0.6 |
| argon-b.xz | 1.0 |
| diamond-a.xz | 2.1 |
| diamond-b.xz | 2.45 |
| large argon files | 0.642345 |
| large diamond file | 2.2037 |

The first four are small and are for development. Section 4 needs a second number nu; choose it yourself, below beta' and above lambda_4.

## 3. The trial files

**Nothing in a file is trusted.** It is a proposal. Any file with the right shapes gives a true statement or UNKNOWN. Refuse a
file with other fields, shapes, types or ranges than those given here.

### 3.1 Container
An xz stream. Unpacked, it is a NumPy `.npz`: a zip archive with one member `<field>.npy` for each field. Fixed are the set of fields (each exactly once), the
type and shape of each, and the ranges below. The order of the members is not fixed. The files we hand over are stored without compression, in `.npy` format 1.0,
C order, little-endian; you may refuse anything else. Refuse a member with pickled Python objects.

| field | type, shape | meaning |
|---|---|---|
| `crystal` | unicode scalar, shape () | `ar` or `diamond` |
| `nk` | int64 scalar | the trial orbitals live on the waves with abs(m)^2 <= nk; 1 <= nk < 100000 |
| `nq` | int64 scalar | the density is given for 0 < abs(m)^2 <= nq; 3 <= nq < 8000 |
| `columns` | int64 scalar | number r of columns; 1 <= r < 1000 |
| `stars` | int64 (S, 3); diamond only | representatives of the stars |
| `s` | uint8 (8, S) | byte planes of the S integers of the density |
| `shift` | int64 (r) | binary shifts, 0 <= shift <= 34 |
| `u` | uint8 (8, r N_w) | byte planes of the integers of the columns; N_w = number of waves |
| `c0`, `c1`, `c2` | float64 (d1+1, d2+1, d3+1, 4, r) | band coefficients on the three wedges |

Each of d1+1, d2+1, d3+1 is between 1 and 64. The arrays c0, c1, c2 have a triple (d1, d2, d3) each; these triples may be equal or different. Their
entries are finite (no NaN, no infinity). nk and nq are independent of each other.

Text: the type of `crystal` is NumPy's `<Un`, where n counts **characters**; each takes 4 bytes (UTF-32, little-endian). So `ar` is `<U2`, 8 bytes, and `diamond` is
`<U7`, 28 bytes. A larger n with zero characters at the end means the same text. The header length in a `.npy` file, in contrast, is in bytes.

### 3.2 Byte planes
For a list of int64 numbers x, z = (x << 1) XOR (x >> 63) (arithmetic shift), read as unsigned. Row j of the array holds byte j (j = 0
lowest) of each z. Back: x = (z >> 1) XOR -(z AND 1).

### 3.3 Waves
All m (equal parity, section 1.1) with |m|^2 <= nk. Write m = g1 (-1,1,1) + g2 (1,-1,1) + g3 (1,1,-1), so g = ((m2+m3)/2, (m1+m3)/2, (m1+m2)/2).
Order: by |m|^2, then lexicographically by (g1, g2, g3), smallest first. The first wave is m = 0.

### 3.4 Density
The 48 operations of the cube permute the components of m and change their signs. A star is an orbit of them. One integer for each
star with 0 < |m|^2 <= nq; s = integer * 2^-56 electrons per cell, and the absolute value of the integer is below 2^62. s_G is real. There is no entry for G = 0;
s_0 is not used anywhere.
- **Argon.** s_G is the same on the whole star. Stars are ordered by |m|^2, and for equal |m|^2 by their first member in the order of
  3.3 applied up to nq.
- **Diamond.** `stars` lists the representatives m1 >= m2 >= m3 >= 0 by |m|^2, then lexicographically, smallest first. The value at another
  member is s_m = eps(m) s_rep, with eps(m) = (-1)^{(sum over i in D of |m_i|)/2}, where D = {i : m_i < 0} if this set has an even
  number of elements, and D = its complement in {1,2,3} otherwise. A star with sigma = m1+m2+m3 = 2 mod 4 and a component equal to 0 must
  have the integer 0 (4.10). (222) has sigma = 6 but no zero component, and is allowed.

The ion potential V_G obeys the same rules.

### 3.5 Trial orbitals
Column j is u_j = (sum over waves G of) U_Gj e_G, with the real number U_Gj = (integer << shift_j) * 2^-34. In `u` the integers are ordered by column
first: all waves of column 1, then all of column 2. The shifted integers are at most 2^35 in absolute value; refuse a
file where one is larger, and test it without overflow.

Three tetrahedra ("wedges") of B, in units of u:

    O=(0,0,0)  X=(1,0,0)  W=(1,1/2,0)  K=(3/4,3/4,0)  L=(1/2,1/2,1/2)  U=(1,1/4,1/4)
    c0: (O; L, K, W), share 3/8      c1: (O; L, U, W), share 3/8      c2: (O; X, U, W), share 1/4

Together with their images under the 48 operations they fill B (4.9); the shares are their parts of the volume. In the wedge (O; A, B, C)

    k = p [ (1-v) A + v ( (1-w) B + w C ) ],   (p, v, w) in [0,1]^3,   mean over the wedge = integral of f 6 p^2 v dp dv dw.

The trial orbital of band b = 1..4 at this k is f_b(k) = sum_j c_bj(k) u_j, where

    c_bj(k) = sum_{i1,i2,i3} C[i1,i2,i3,b,j] T_{i1}(2p-1) T_{i2}(2v-1) T_{i3}(2w-1)

with Chebyshev polynomials T_i, T_i(cos t) = cos(i t). The float64 numbers C are exact binary fractions. The four orbitals are only nearly
orthonormal. At p = 0 and v = 0 they need not be functions of k; this is a set of measure zero.

On the other images of the wedges the trial orbitals are defined by symmetry (4.10). You never need them explicitly.

## 4. Theorems you may use

Notation. |f| is the norm, |A| of a matrix the operator norm, |A|_F the Frobenius norm. |f|_h^2 = sum_{G != 0} h_G |f_G|^2. For a k, U = U(k) is the
matrix with the n trial orbitals as columns. H = H_v unless stated. S = U*U, F = S - 1, M = U*HU - nu S. K = largest |G| of the trial waves. X is a free n x n
matrix for each k. theta = w0 - v, and tau is any number with tau >= sum_{G != 0} |theta_G|.

Domain: v is bounded, V_nl(k) is bounded and of finite rank. H(k) is bounded below, self-adjoint, with compact resolvent; its form domain
D = {sum (1+|G|^2)|f_G|^2 finite} does not depend on k. <f, Hf> means the value of the form.

### 4.1 Lemma 1 (energy identity)
For each state with finite energy

    E(gamma) = 2 <Tr H gamma_k> - (1/2)|s|_h^2 + (1/2)|rho - s|_h^2 + t,   |t| <= 2 n tau.

*Proof.* (1/2)|rho|_h^2 = Re sum h_G s_G conj(rho_G) - (1/2)|s|_h^2 + (1/2)|rho-s|_h^2. The first sum and the V term together are the integral of w0 rho,
and w0 = v + theta. |theta(x)| <= tau, rho >= 0 and the integral of rho is 2n. QED

### 4.2 Lemma 2 (lower bound of a sum of eigenvalues)
Let A be self-adjoint, bounded below, with compact resolvent, lambda_{n+1}(A) >= beta. Let Y have n orthonormal columns in the domain of A,
and let D = Y*(beta - A)Y be positive definite. Then exactly n eigenvalues are below beta, and

    sum_{i<=n} lambda_i(A) >= Tr Y*AY - Tr[ D^{-1} Y*A(1-YY*)AY ].

*Proof.* B = beta - A is positive definite on the span of Y, so it has at least n positive eigenvalues; by hypothesis at most n. Call them
a_1..a_n, L = diag(a_i), and Z the n x n matrix of the components of Y on their eigenvectors. Then 0 < D <= Z*LZ, so Z is invertible, and
(BY)*(BY) >= Z*L^2Z. Hence Tr D^{-1}(BY)*(BY) >= Tr (Z*LZ)^{-1} Z*L^2Z = Tr L = n beta - sum lambda_i. And (BY)*(BY) = D^2 + (AY)*(1-YY*)(AY). QED
(The columns of Y are only in the domain of A, perhaps not in that of A^2. So Y*A(1-YY*)AY in the statement means (AY)*(1-YY*)(AY).)

### 4.3 Proposition 1 (both ends)
Hypotheses, for almost every k in B, with constants beta > 0, 0 <= eps < 1, mu > 0, mbar:
- (H1) lambda_{n+1}(H(k)) >= nu + beta;
- (H2) |F| <= eps;
- (H3) M <= -mu and |M| <= mbar;
- (H4) the trial orbitals outside the wedges are the symmetry images of those inside, so that each zone mean below is the sum of the
  wedge means with their shares, and the density of the trial state is symmetrised (4.10).

Put delta = beta + mu/(1+eps), q = <|F|_F^2>, R = <|HU - UX|_F^2>, and

    B0 = 2 nu n + 2 <Tr[(1-F) M]> - (1/2)|s|_h^2.

Let sigma be the density of 2 U(1-F)U* (zone mean, symmetrised), a >= |sigma - s|_h, and c_K^2 = sum over 0 < |G| <= 2K of h_G.

**Theorem A.** Under (H1)-(H4): E >= B0 - 2 mbar q/(1-eps) - 2R/(delta(1-eps)) - 2 n tau.

**Theorem B.** Under (H2), |M| <= mbar and (H4): E <= B0 + 2 mbar q/(1-eps) + (1/2)(a + 2 c_K q)^2 + 2 n tau.

*Proof.* Y = U S^{-1/2} has orthonormal columns, and A = H - nu has Y*AY = S^{-1/2} M S^{-1/2}. S^{-1} = 1 - F + F S^{-1} F, so Tr Y*AY = Tr S^{-1}M differs from
Tr(1-F)M by at most mbar |F|_F^2/(1-eps). Each has the factor 2 in the energy.
A: since <Tr gamma_k> = n, 2<Tr H gamma> = 2 nu n + 2<Tr A gamma>. By (H3) Y*AY <= -mu/(1+eps), so A has n eigenvalues below 0; by (H1) the others are positive. So
Tr A gamma_k >= sum_{i<=n} lambda_i(A) for every 0 <= gamma_k <= 1, whatever its trace. Use Lemma 2 with D >= delta. Since (1-YY*)U = 0, (1-YY*)AY = (1-YY*)(HU-UX)S^{-1/2}, with
squared Frobenius norm at most |HU-UX|_F^2/(1-eps). Drop |rho - s|_h^2 >= 0 in Lemma 1.
B: take gamma_k = YY*. YY* - U(1-F)U* = U F S^{-1} F U* >= 0 has trace |F|_F^2, so each density coefficient differs from sigma_G by at most 2q, and both
densities vanish for |G| > 2K. QED

Remark: if M <= 0, Tr F S^{-1} F M lies between -mbar|F|_F^2/(1-eps) and 0.

### 4.4 Proposition 2 (sharper residual term)
Put Delta(k) = beta S - M and Q(k) = (HU-UX)*(HU-UX). In Theorem A, 2R/(delta(1-eps)) may be replaced by 2<Tr Delta^{-1} Q>. If 0 < d <= Delta(k) <= d' for all
k, this is at most 2<Tr[(d + d' - Delta) Q]>/(d d'). d = delta(1-eps) is allowed.

*Proof.* In Lemma 2, D = S^{-1/2} Delta S^{-1/2}, so the S^{-1/2} cancel in the trace. For d <= x <= d', (x-d)(d'-x) >= 0 gives 1/x <= (d+d'-x)/(d d'). Delta >= beta S + mu >= beta(1-eps) + mu >= delta(1-eps). QED

### 4.5 Proposition 3 (another nonlocal part)
Let Vt(k) be self-adjoint and measurable in k, with |V_nl(k) - Vt(k)| <= e for all k. Let Et be the infimum with Vt in place of V_nl, and Ht = H - V_nl + Vt. Then |E - Et| <= 2 n e and
lambda_{n+1}(Ht(k)) >= lambda_{n+1}(H(k)) - e.

*Proof.* |Tr (V_nl - Vt) gamma_k| <= e Tr gamma_k; the spin factor 2 and <Tr gamma_k> = n give 2ne. The second part is Weyl's inequality. QED

So you may use in 4.3 a finite Vt (for instance polynomial in k), with beta = beta' - e - nu, all quantities formed with Ht, and 2ne added on both
sides. Define Vt in the wedges and on their images by symmetry; its jumps between images do no harm, because nothing in 4.3 needs continuity in k.
It must be measurable, or the zone means have no meaning. A Vt that is a polynomial in k on each of finitely many wedges and images is.

### 4.6 Lemma 6' (from vertices to a cell)
Let the cell be the convex hull of k_1..k_N. Let T be a fixed subspace of codimension at most n, and C2 >= 0, such that for each f in T and D the function
<f, V_nl(.) f> is continuous on the cell with second derivative at most C2 |f|^2 along every unit-speed segment. Let Lc >= sum t_i |k_i - k|^2 for every
k = sum t_i k_i of the cell (t_i >= 0, sum 1). If, for all i and all f in T and D,

    <f, H(k_i) f> >= ( beta' + (1 + C2/2) Lc ) |f|^2,

then lambda_{n+1}(H(k)) >= beta' for all k of the cell.

*Proof.* Let g(k) = <f, V_nl(k) f>. g - (C2/2)|k|^2|f|^2 is concave, so g(k) >= sum t_i g(k_i) - (C2/2)|f|^2 sum t_i|k_i-k|^2. For the kinetic part,
|G+k|^2 = sum t_i |G+k_i|^2 - sum t_i |k_i-k|^2. v does not depend on k. So <f,H(k)f> >= beta'|f|^2 on T. The span of n+1 lowest eigenvectors meets T in a nonzero
vector. QED

The subspace must be the same at all vertices of a cell. Bounds of lambda_{n+1} at the vertices alone prove nothing: for free waves |G+k|^2, G = 0, +-1 on
a line, n = 2, and the cell [-c, c] with 0 < c < 1/2, lambda_3 = (1+c)^2 at both ends but 1 in the middle.

### 4.7 Lemma 7 (the infinite matrix at the vertices)
Let J, I, Q be a disjoint cover of all G with P = J u I finite. For a cell let x_G <= |G+k_i|^2 for all vertices, with x_G >= X_Q on Q. Let b >= |v_QQ|; b = sum |v_G|
works. Write V_nl = V+ - V-, V+- = P(k) h+- P(k)*, with h = h+ - h-, h+- >= 0. Take 0 < eta < 1, zeta > 0, and at the vertex k_i

    Z = (1-eta)(V+)_PP - (1+zeta)(V-)_PP,     r >= (1/eta - 1)|(V+)_QQ| + (1 + 1/zeta)|(V-)_QQ|      (V- = 0: drop its terms)
    alpha = beta' + (1 + C2/2) Lc
    c = X_Q - b - alpha - r,      required > 0
    N = (v^2)_PP - (v_PP)^2,      (v^2)_{GG'} = sum over all G'' of v_{G-G''} v_{G''-G'}
    A = diag(x_G - alpha)_I + v_II + Z_II - N_II/c,     required A >= a0 > 0
    Bm = v_IJ + Z_IJ - N_IJ/c
    W = diag(|G+k_i|^2 - alpha)_J + v_JJ + Z_JJ - N_JJ/c + (1/2) T T* - [X*Bm + Bm*X - X*A X] - (|Bm - A X|^2/a0) 1_J

with 1_J the identity on J (the last term is a number times the identity), any matrix X, and a matrix T with n columns on J that is the same for all vertices of the cell. If W >= 0 at each vertex, then lambda_{n+1}(H(k)) >= beta' on the cell.

*Proof.* For f = (y, z) on P and Q, |V+^{1/2}(eta^{1/2} y + eta^{-1/2} z)|^2 >= 0 gives <f,V+f> >= (1-eta)<y,V+y> - (1/eta-1)<z,V+z>, and similarly
<f,V-f> <= (1+zeta)<y,V-y> + (1+1/zeta)<z,V-z>. So on Q the form of H - alpha is at least c|z|^2, and 2Re<z,v_QP y> >= -c|z|^2 - |v_QP y|^2/c, with |v_QP y|^2 = <y,Ny>. What is left
is a form on P. Minimise over the part on I: this subtracts Bm*A^{-1}Bm = X*Bm + Bm*X - X*AX + (Bm-AX)*A^{-1}(Bm-AX), and the last
term is at most (1/a0)(Bm-AX)*(Bm-AX) <= (|Bm-AX|^2/a0) 1_J, because A >= a0. So on the subspace {T*f_J = 0}, of codimension at most n,
<f,H(k_i)f> >= alpha|f|^2 if W >= 0. Use Lemma 6'. QED

Notes. alpha, not beta', stands everywhere, also in c. T may change from cell to cell; X, a0, eta, zeta also between the vertices. For class (W): b has to bound the
sum of |w_G| for all w in (W), and errors of the finite blocks have to be added. In particular sum_{|m|^2 > nq} |V_G| enters (4.11). Weyl's inequality
from one potential to all of (W) is the simplest way: the difference of two members of (W) has norm at most the sum of the differences of the coefficients.

Blocks at one vertex. The operations that fix k_i may split the finite matrices. Take an orthonormal basis of J and one of I in which the kinetic part, v, Z and N are block diagonal. Choose X and T T* block
diagonal too; then W is block diagonal, and W >= 0 may be tested block by block. A number times the identity is the same in every such basis: subtract |Bm-AX|^2/a0, with the norm of the whole matrix, from
the diagonal of each block. The norm of the same block of Bm - AX is also enough, because (Bm-AX)*A^{-1}(Bm-AX) is block diagonal. Remember that T is the same for all vertices of a cell, and
that they have different symmetries. This splitting only saves work; you can do without it.

GAP by symmetry. It is enough to treat the three wedges (4.9), in one of two ways.
(a) Prove lambda_5(H_v(k)) >= beta' + tw on the wedges, where tw >= sum_G |w_G - v_G| for every w in (W). v has the symmetry (2.1), so Lemma 3 of 4.10 gives the same bound on all of B. Only then go to w, by
Weyl's inequality at each k.
(b) Prove lambda_5(H_w(k)) >= beta' on the wedges for all w in (W). H_w(kT) is unitarily equivalent to H_{w'}(k) with w'_G = chi_T(G) w_{GT} (the proof of Lemma 3), and w' is in (W) because w0 has the symmetry.
Lemma 3 does not apply to a single w without the symmetry.

### 4.8 Meshes of the wedges
**Kuhn subdivision.** A tetrahedron with vertices V_0..V_3 in a chosen order, E_i = V_i - V_{i-1}, is {V_0 + sum x_i E_i : 1 >= x_1 >= x_2 >= x_3 >= 0}. The planes x_i in (1/m)Z and
x_i - x_j in (1/m)Z cut it into m^3 tetrahedra, each with successive edges E_{pi(1)}/m, E_{pi(2)}/m, E_{pi(3)}/m for a permutation pi.

**Loss.** In Lemma 6', Lc = (3/8) max_S |sum_{i in S} E_i|^2/m^2 is allowed, S over the nonempty subsets of {1,2,3}. *Proof.* sum t_i|k_i-k|^2 = sum_{i<j} t_i t_j |k_i-k_j|^2 <= (max edge)^2 (1 - sum t_i^2)/2 <= (3/8)(max edge)^2;
each edge is a sum of E_i/m over a subset.

**Better, if the three E_i are orthogonal to each other**: Lc = |V_3 - V_0|^2/(4 m^2). *Proof.* With c the middle of the longest edge, sum t_i|k_i-k|^2 = sum t_i|k_i-c|^2 - |k-c|^2, and
each vertex has |k_i-c| <= half the longest edge: k_i - c has components +-1/2 of the three orthogonal steps. In units of u^2 the squared steps are, for the
orders O,L,K,W and O,L,U,W: 3/4, 3/8, 1/8; for O,X,U,W: 1, 1/8, 1/8. So Lc = (5/16) u^2/m^2. The order of the vertices matters.

### 4.9 Lemma 4 (the wedges fill the zone)
The 48 images of the three wedges of 3.5 cover B, and overlap only in sets of measure zero.
*Proof.* They lie in the sector x1 >= x2 >= x3 >= 0 of B, whose images under the 48 operations fill B without overlap. In units of u^3 the volumes are 1/32, 1/32, 1/48, sum 1/12 = 4/48, and B has volume 4. They do
not overlap: x1 - 2x2 + x3 is 0 at O, L, W, and -3/4 at K, +3/4 at U, 1 at X; -x1 + 2x2 + 2x3 is 0 at O, U, W, and -1 at X, 3/2 at L. So the first form separates (OLKW) from the
other two and the second separates these. QED

### 4.10 Symmetry
Let T be one of the 48 operations: it permutes the components of m and then changes the signs of some. Let Ns be the set of the components *of m*
that get a minus sign. Argon: put chi_T(m) = 1. Diamond: let D = Ns if |Ns| is even and D = the complement of Ns if |Ns| is odd, and

    chi_T(m) = (-1)^{(sum_{i in D} m_i)/2}.

D has 0 or 2 elements, and all m_i have the same parity, so the exponent is an integer. It is linear in m, so chi_T(m+m') = chi_T(m) chi_T(m').

**Lemma D1 (diamond).** With c(m) = cos(pi sigma(m)/4) and d(m) = sin(pi sigma(m)/4): c(mT) = chi_T(m) c(m) and d(mT) = (-1)^{|Ns|} chi_T(m) d(m).
*Proof.* sigma(mT) = sigma(m) - 2 sum_{Ns} m_i. Let 2e = sum_D m_i. If |Ns| is even, sigma(mT) = sigma - 4e, and both functions get (-1)^e. If |Ns| is odd,
sum_{Ns} m_i = sigma - 2e, so sigma(mT) = -(sigma - 4e): c gets (-1)^e and d gets -(-1)^e. QED

The rule of 3.4 is this one: m comes from its representative by a permutation (chi = 1), followed by the sign changes at its negative components; e is formed with the
components of the representative, permuted, which are the |m_i|.

**Lemma 3.** If w_{GT} = chi_T(G) w_G, then H_w(kT) is unitarily equivalent to H_w(k) through (Pi_T f)_{GT} = chi_T(G) f_G.
*Proof.* |GT+kT| = |G+k|. w and chi are as needed since chi is multiplicative. For V_nl: the s functions are invariant, the three p functions with equal h_1 turn into each other by an orthogonal matrix, and by D1
the two real columns of diamond get the factors 1 and +-1, while h is a multiple of 1 on them. QED

V_G and s_G obey the rule. So lambda_i(kT) = lambda_i(k), and a mean of such a function over B is the sum of the wedge means with their shares. Define the trial
orbitals on the image of a wedge by U(kT) = Pi_T U(k), for almost every k: a point on the boundary of an image can belong to several images, and there any
one choice will do, since these points have measure zero. If sigma^W is the density made from the three wedges alone (with the shares), the density of the
whole trial state is

    sigma_G = (1/48) sum_T chi_T(G) sigma^W_{GT}        (real, and sigma_{GT} = chi_T(G) sigma_G).

**Lemma D2 (diamond).** Some T with mT = m has chi_T(m) = -1 exactly if sigma(m) = 2 mod 4 and a component of m is 0. On these stars every symmetric density vanishes.
*Proof.* Let mT = m. If c(m) != 0, D1 gives chi_T(m) = 1. If c(m) = 0, then sigma = 2 mod 4, d(m) != 0, and D1 gives chi_T(m) = (-1)^{|Ns|}. If a component is 0, the change of its sign alone keeps
m and has chi = -1. If none is 0, the product of the components of mT is (-1)^{|Ns|} times that of m and equal to it, so chi = 1. QED

### 4.11 Lemma D3 (tail of the ion potential)
Let at = 1 (argon) or 2 (diamond), f(N) = |V1_G| at |m|^2 = N, and cnt(N) = 2(2 N^{1/2} + 1)^2, a bound of the number of integer m with |m|^2 = N. Let g = u^2 r^2/2, and
rho = e^{-g}((N2+1)/N2)^2 < 1. If Z > 0, C2 >= 0 and C1 + 3 C2 <= 0, then

    sum_{|m|^2 > N1} |V_G| <= at sum_{N1 < N <= N2} cnt(N) f*(N) + at cnt(N2+1) f*(N2+1)/(1 - rho),

where f*(N) = (2/Omega) e^{-gN} [4 pi Z/(u^2 N) + (2 pi)^{3/2} r^3 (|C1 + 3C2| + C2 u^2 r^2 N)].
*Proof.* Under the sign conditions all terms of V1 have one sign, so f = f*. cnt(N): two components fix the third up to sign. For N > N2 the ratio cnt(N+1) f*(N+1)/(cnt(N) f*(N)) is at most
e^{-g} ((N+1)/N)^2, since cnt(N) grows by at most the factor (N+1)/N and the bracket by at most the same. QED
For small N you can count the vectors m exactly.

### 4.12 Gram matrices of projector columns
**Lemma P1.** For functions f, g on R^3 and alpha > 0 let N(f)^2 be the integral of |f|^2 e^{2 alpha |x|^2}, finite. Then for each k

    | Omega^{-1} sum_G conj(f^(G+k)) g^(G+k) - <f,g> | <= Sig N(f) N(g),     Sig = sum_{R != 0} e^{-alpha|R|^2/2} <= 57 t(1+t)/(1-t)^3,   t = e^{-alpha a^2/4}.

*Proof.* First the lattice sum: the left sum over G is sum_R e^{-ik.R} times the integral of conj(f(x)) g(x+R). Put f_k(x) = e^{-ik.x} f(x), and let C be the set of points at
least as near to 0 as to any other R. On C, |x+R| >= |R|/2, so the norm of f_k(.+R) in L^2(C) is at most e^{-alpha|R|^2/4} N(f), which is summable over R. So
f_per = sum_R f_k(.+R) converges in L^2(C), and in L^1(C), and the integral of e^{-iG.x} f_per over C is f^(G+k). The same holds for g. Parseval on C turns the left sum into the
integral of conj(f_per) g_per over C. This is a double sum over translates R', R'', absolutely convergent by the same bound. With R'' = R' + R the sum over R' unfolds C to R^3 and leaves, for each R,
the integral of conj(f_k(x)) g_k(x+R) = e^{-ik.R} conj(f(x)) g(x+R). Now |x|^2 + |x+R|^2 >= |R|^2/2 and Cauchy-Schwarz bound each R != 0. The
lattice has |R|^2 = j a^2/2, j = 1, 2, ..., with at most (2(2j)^{1/2}+1)^3 <= 57 j^2 vectors for each j. QED
For projector functions times polynomials N is finite if 2 alpha < 1/r_l^2; for argon alpha = 1/(4 r_1^2) is a possible choice.

**Lemma P1' (two atoms).** For the two different atoms r_a != r_b of diamond and every k,

    | Omega^{-1} sum_G e^{iG.(r_a - r_b)} conj(f^(G+k)) g^(G+k) | <= Sig' N(f) N(g),     Sig' <= e^{-3 alpha a^2/32} [4 + 16t/(1-t)^2 + 8t/(1-t)],  t as in P1.

There is no main term here: the whole sum is small.
*Proof.* As before (translates of a moved function are summable in the same way), with the shifts D = R +- (r_a - r_b) in place of R. They are D = (a/4) j with j odd in all components, and the sum of the components of j is fixed mod 4, so exactly half of
the sign patterns of each (|j1|,|j2|,|j3|) occur. |D|^2 = (8i+3)a^2/16, i >= 0. For i = 0 these are 4 vectors. For i >= 1 write |j1| = 2a1+1, |j2| = 2a2+1: then a1(a1+1)/2 <= i, so a1 <= (2i)^{1/2}, the same
for a2, and |j3| follows; so there are at most 4((2i)^{1/2}+1)^2 <= 16i + 8 vectors. QED

### 4.13 Theorem 1 (curvature of V_nl: a value for C2)
Let Z_j, j = 0, 1, 2, have the columns Omega^{-1/2} e^{-iG.r_a} (z^j p_i)^(G+k), where z is the third coordinate. Let M have the blocks M_11 = 2h, M_02 = M_20 = -h, others 0. Let
Gam be the set of Hermitian matrices whose entries are within the bounds of P1, P1' of the integrals <z^j p_i, z^{j'} p_i'> (of 0 for two different atoms). If the largest eigenvalue of L*ML is at most C2, C2 >= 0, for all
L L* in Gam, then for every k, unit vector xi and f

    (d/dt)^2 <f, V_nl(k + t xi) f> <= C2 |f|^2     for all t.

*Proof.* The lattice stays where it is; only the functions are rotated. Let O be a rotation with O e_z = xi, and q_i(x) = p_i(O^{-1}x). The s functions do not change, and the three p functions turn into
each other by an orthogonal matrix, which commutes with h because h is the same for the three. So V_nl is the same operator with q_i in place of p_i, on the same G. The derivative of q_i^(G+k) along xi is the
transform of -i(xi.x) q_i. So V_nl'' = P''hP* + 2P'hP'* + PhP''* = Y M Y*, Y = (Y_0, Y_1, Y_2), with the phases of P' and P'' absorbed. Y_j is Z_j with (xi.x)^j q_i(x) = (z^j p_i)(O^{-1}x) in place
of z^j p_i. The largest eigenvalue of Y M Y* is that of L*ML or 0, where LL* = Y*Y. P1 and P1' hold for all functions, and the lattice enters their bounds only through the lengths |R| and |D|. The integrals
<f,g> and N(f) over R^3 do not change under O. So the bounds for Y*Y are those computed with z^j p_i, and Y*Y is in Gam. QED
In argon the entries between functions of equal parity are real and those of opposite parity imaginary, and M joins equal parity only; so after multiplying the odd columns by i, real symmetric matrices are enough. The cruder
bound |h|(2|P''||P| + 2|P'|^2) is also valid.

### 4.14 Theorem 2 (polynomial in k for V_nl: a value for e)
Fix k0, a degree d and K_p. Let kap = k - k0, |kap| <= rho, and |k| <= k_max, for the k in use. (For the wedges, k0 = uW/2 has rho = (5^{1/2}/4) u; and k_max = (5^{1/2}/2) u.) For k in a wedge Pt(k) has in the rows
|G| <= K_p the entries

    Pt(k)_{G,(a,i)} = Omega^{-1/2} e^{-iG.r_a} (Taylor polynomial of total degree d in kap of p_i^(G+k0+kap)),

with the exact phases, and 0 in the other rows. Vt = Pt h Pt*. So Pt is P of 1.4 with p_i^ replaced by its Taylor polynomial; the factor Omega^{-1/2} stays. With the two real columns of diamond (1.4) the
factor is (2/Omega)^{1/2}, and cos(pi sigma/4), sin(pi sigma/4) stand in place of the phases. The factor (-i)^l may be left out, as in 1.4.

For l = 0, 1 let Sl have the entries (rho^{d+1}/(d+1)!)^2 times the integral of z^{2d+2} p_i p_j (l = 1: p_i = p_j = the function with m = z), Sl^a the same with e^{2 alpha|x|^2} in the integral. Let A = the largest eigenvalue, over l, of
h_l^{1/2}(Sl + Sig Sl^a)h_l^{1/2}, h_l in Ry. In diamond use Sig + Sig' in place of Sig. Let P* >= |P(k) h^{1/2}| for all k; the same formula with the factor 1 in place of (rho^{d+1}/(d+1)!)^2 z^{2d+2} gives such a number P*^2.
Let Bt >= |(P(k) h^{1/2}) on the rows |G| > K_p|^2. Then with dl^2 = A + Bt

    |V_nl(k) - Vt(k)| <= e = dl (2 P* + dl).

*Proof.* |e^{-iy} - sum_{j<=d} (-iy)^j/j!| <= |y|^{d+1}/(d+1)! for real y. So on the kept rows P - Pt has as columns the transforms at G + k0 of functions bounded by |kap.x|^{d+1}/(d+1)! |p|, for every linear combination p. Apply P1 to the whole
combination, with all rows added. What is left are integrals over R^3; rotate the functions in them, not the lattice, so that kap lies on the z axis (as in 4.13). Parts with different l or m then separate by parity and by the rotation about z, and among the p functions m = z is the largest (Hoelder's inequality). Finally P h P* - Pt h Pt* =
P h D* + D h P* - D h D*, D = P - Pt. QED
This needs h >= 0, which holds here; h^{1/2} is the positive root.

**Lemma 2T (a value for Bt).** Let Phi_0(y) = pi^{5/2} (32 r_0^3/(4 pi)) (1 + (4/15)(3 - r_0^2 y)^2) e^{-r_0^2 y}, Phi_1(y) = pi^{5/2} (64 r_1^5/3)(3/(4 pi)) y e^{-r_1^2 y}. Let y0 = (K_p - k_max)^2, K_p > k_max, and take b > 0 with
x0 = r_0^2 y0 > 3, 2 r_0^2/(x0 - 3) < r_0^2 - b, 1/y0 < r_1^2 - b (b = 3/(2 y0) is natural). Then

    Bt(K_p) = (|h_0| Phi_0(y0) + |h_1| Phi_1(y0)) e^{b y0} (pi/b)^{3/2} (1 + T1)/(2 pi)^3,   T1 = 57 t(1+t)/(1-t)^3,  t = e^{-a^2/(8b)}.

Diamond: replace the bracket by 2 |h_0| Phi(y0), Phi(y) = 8 pi^{3/2} r_0^3 e^{-r_0^2 y}, with the only conditions K_p > k_max and b < r_0^2.
*Proof.* |.|^2 is at most the trace, Omega^{-1} sum_{|G|>K_p} of |h_0|Phi_0 + |h_1|Phi_1 at |G+k|^2 >= y0. Under the conditions Phi(y)e^{by} does not increase for y >= y0. So each term is at most Phi(y0)e^{b y0}e^{-b|G+k|^2}; sum over
all G with Poisson's formula. QED

**Theorem 2' (sharper e).** Let K_2 > K_p > k_max; in argon also K_p > k_max + 1/r_1. Let Hs(y) = Omega^{-1}(|h_0|Phi_0(y) + |h_1|Phi_1(y)) (diamond: Omega^{-1} 2|h_0|Phi(y)), and c_N the number of G with |m|^2 = N. Put

    Tt = Bt(K_2) + (1/2) sum over K_p < N^{1/2}u <= K_2 of c_N [ Hs((N^{1/2}u - k_max)^2) + Hs(N u^2) ],     as = A^{1/2}(2 P* + A^{1/2}).

Then |V_nl(k) - Vt(k)| <= (1/2)( as + Tt + ((as - Tt)^2 + 4 P*^2 Tt)^{1/2} ).
*Proof.* Split the rows at K_p. Vt is 0 outside the kept block. The blocks of the difference have norms at most as (kept rows, as in Theorem 2 without Bt), P* Tt^{1/2} and Tt, where Tt bounds the squared norm of the rows beyond K_p. The norm of the 2 x 2 matrix of
block norms bounds the norm. For Tt take G and -G together: both |+-G+k| >= |G| - k_max, and one of them has |+-G+k|^2 >= |G|^2. Hs is decreasing where it is used. QED

**Rounded polynomials.** If Ph is any matrix with |(P - Ph)h^{1/2}| <= om, h >= 0, then |V_nl - Ph h Ph*| <= om(2 P* + om). So coefficients of Pt may be rounded; add the rounding to dl.

**Images of the wedges.** Do not continue the Taylor polynomial about k0 to the image of a wedge. For k in a wedge and an operation T *define* Vt(kT) = Pi_T Vt(k) Pi_T*, with Pi_T of 4.10.
By the proof of Lemma 3, V_nl(kT) = Pi_T V_nl(k) Pi_T*. So |V_nl(kT) - Vt(kT)| = |V_nl(k) - Vt(k)| <= e. Where two images meet, either choice will do. The images fill B (4.9), and both claims are
about k in B only, so nothing more is needed.

**Points outside B**, if you want them. Let k = k' + G0, k' in B. Then P(k)_{G,(a,i)} = e^{iG0.r_a} P(k')_{G+G0,(a,i)}: the rows are relabelled, and the constant phase of each atom cancels in V_nl. The
approximation has to be carried along: *define* Vt(k)_{GG'} as Vt(k')_{G+G0,G'+G0} with the same phases. Its rows are those with |G+G0| <= K_p, not those with |G| <= K_p. Then e is the same. With
the fixed sphere |G| <= K_p, or with the Taylor polynomial about k0 taken at k, the bound would be false for large k.

**Size of the far rows in Lemma 7.** |(V+)_QQ| is the largest eigenvalue of h^{1/2}(Gram matrix of all rows - Gram matrix of the rows in P)h^{1/2}; P1 and P1' enclose the first Gram matrix.

### 4.15 Putting it together
With GAP PROVED for beta', e from 4.14, and eps, mu, mbar, q, R, B0, a formed with Ht:

    beta = beta' - e - nu,   delta = beta + mu/(1+eps),
    lower = B0 - 2 mbar q/(1-eps) - 2R/(delta(1-eps)) - 2 n tau - 2 n e,
    upper = B0 + 2 mbar q/(1-eps) + (1/2)(a + 2 c_K q)^2 + 2 n tau + 2 n e.

GAP covers w = v, so (H1) holds. Also lambda_4(H_v(k)) <= nu - mu/(1+eps) + e for all k: with GAP this proves a true gap between bands 4 and 5.

**The steps of ENERGY**, for k in the three wedges:
1. v from 2.1. tau >= sum_{0 < |m|^2 <= nq} |w0_G - v_G| + sum_{|m|^2 > nq} |V_G|; the second sum from 4.11.
2. d, K_p and Vt, with e from 4.14. Choose nu < beta' - e; this is a hypothesis (beta > 0). Advice: take nu above lambda_4 as you know it from the trial orbitals, or (H3) will fail.
   That lambda_4 < nu for the exact operator is not a hypothesis of Theorem A. It uses (H1), (H2) and (H3) for Ht, and (H3) is checked in step 4.
3. U, F = U*U - 1, Ht U and M = U*Ht U - nu(1+F). Ht U has more rows than U: v reaches to |G| <= K + nq^{1/2} u, and Vt to |G| <= K_p. Every row counts in R. Beyond both radii Ht U is exactly 0.
4. eps, mu and mbar, valid at every k. Check eps < 1, mu > 0, beta > 0.
5. X(k), any n x n matrix. U*Ht U is a good choice, and an approximation of it is as valid, if the same X is used everywhere in R.
6. q, <Tr[(1-F)M]>, R and the density sigma^W, each as the sum of the three wedge means (3.5) times their shares 3/8, 3/8, 1/4.
7. sigma from sigma^W by the mean over the 48 operations (4.10), with the spin factor 2. a >= |sigma - s|_h. The sum goes over all G != 0 with |G| <= max(2K, nq^{1/2} u); s_G = 0 beyond nq and
   sigma_G = 0 beyond 2K.
8. |s|_h^2, c_K, B0, and both ends, rounded outwards.

Why the wedges are enough: on the image under T put U(kT) = Pi_T U(k), Vt(kT) = Pi_T Vt(k) Pi_T* and X(kT) = X(k), for almost every k (see 4.10). The kinetic part and v have the symmetry, so Ht(kT) = Pi_T Ht(k) Pi_T*. So F, M,
|Ht U - U X|_F and the bounds at kT are those at k. Only the density changes, by the rule of 4.10.

**Polynomials.** k is a polynomial of degree 1 in each of p, v, w (3.5), and so is kap. With Vt of 4.14 the entries of U, F, Ht U and M are then polynomials in (p, v, w). In the variable number i their
degrees are at most d_i, 2 d_i, d_i + D and 2 d_i + D, where D = max(2, 2d) with d the degree of 4.14. If X is a polynomial too, every integrand of step 6, with the factor 6 p^2 v, is a polynomial of known
degree. You can compute its integral exactly, or by an integration rule that is exact for this degree, with rounding errors only. With another X or another Vt you have to bound the integration error.

(H2) and (H3) are needed at every k, not only at sample points. One way: write the entries of F and M in products of Chebyshev polynomials. Since |T_i| <= 1, the constant term and the sum of the absolute
values of the other coefficients enclose an entry on the whole wedge. Splitting the wedge makes this sharper. Values at finitely many points bound a polynomial only together with a proved inequality for its degree.

## 5. Output
For GAP: `PROVED` or `UNKNOWN`. Never "false": a failed proof is UNKNOWN. For ENERGY: `PROVED` with both ends, or `UNKNOWN` if GAP or a hypothesis was not proved or
the ends are not finite. If your ENERGY program does not prove GAP itself, print `PROVED IF GAP` instead of `PROVED`, with both ends and the exact statement of GAP that is assumed: the sha256 of the
file, beta', and all w in the class (W) of 2.1. Print
- the sha256 of the file and the inputs as fractions;
- both ends as exact fractions, and as decimals rounded outwards;
- GAP: the subdivision used, C2 and Lc with their proofs or enclosures, and the smallest proved slack over the cells;
- ENERGY: each error term with its proved bound: tau, e and its parts, eps, mu, mbar, q, R, a, c_K, the rounding of all inputs, the quadrature or integration error of each zone
  mean, and what they contribute to each end;
- a list of each theorem used, from here or your own, with the place where each hypothesis is checked.

State what you assume of the software: the ball or interval library, the compiler, the decoder of the file.

## 6. Changes

An independent program for GAP was written from the version of this file with sha256
`b8e35903a7d00ff380f5ecff82024e2b2952ffcad2972d2601ceff5c194b7f44` (commit dbfa7e7), **before** the repairs below. Its author had only that version, and reported the
points marked (R). We found the others when we read the file again for ENERGY. The model, the inputs and the bounds of the theorems are unchanged.

- 2.1 (R): v is rounded once for each star, with a rule for ties, and carried over the star by its signs. Before, a tie could break the symmetry that 4.10 needs. A rounding
  of your own must have the same property.
- 2.3, 5: what to do if ENERGY is written without GAP.
- 3.1 (R): ranges of nk, nq and r; the three degree triples are independent and may be equal; the length of a text counts characters; which details of the container are fixed.
- 3.1, 3.5: the coefficients must be finite; a file with too large shifted integers is refused.
- 4.7 (R): |Bm - AX|^2/a0 is a number times the identity on J. The step in the proof and the use with blocks are added. The reduction to the wedges says where the symmetry
  of the potential is used.
- 4.13 (R): the proof rotated the lattice. It now rotates the functions and their integrals. The bound is the same.
- 4.14 (R): Pt had lost the factor Omega^{-1/2}. The approximation on the images of the wedges and outside B is now defined; relabelling the rows of V_nl alone did not give
  the bound. The proof of Theorem 2 rotates functions, not the lattice.
- 4.15: the steps of ENERGY, why the wedges are enough, the degrees of the polynomials, and a way to (H2) and (H3) at every k.

A program for ENERGY was written later, from the version with sha256
`33d7271fda9235c831548ef9be033d9b6694a9b8fbf628f9d6680e94b26f8736`, **before** the repairs of wording below. None of them changes a formula, a bound or a number.

- 4.2: (BY)*(BY) in place of Y*B^2Y, which asks for too much of Y.
- 4.5: Vt must be measurable in k.
- 4.10, 4.15: the equalities that define the trial orbitals, Vt and X on the images hold for almost every k.
- 4.12: the proof of the lattice sum for functions of which only the weighted L^2 norm is known to be finite.
- 4.15, step 2: lambda_4 < nu is advice for the choice of nu, not a hypothesis.
