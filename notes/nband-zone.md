# N occupied bands over the whole zone, on any lattice: the inequalities a checker needs

2026-12-29. The certificate of [rhf-local-psp.md](rhf-local-psp.md) ("the helium note") is for one occupied band on the fcc lattice with a cubic
grid. The next crystal, hcp helium, has N = 2 bands and an m1 × m1 × m3 grid. Here are the bounds for N bands and a general lattice, each with its
proof, from which a zone checker can be written. There is no checker, no run and no energy here.

Labels: **[proven]** the proof is complete here, given what it cites; **[assumed]** a hypothesis that a checker or another proof must supply;
**[tested]** by [`tests/test_nband_zone.py`](../tests/test_nband_zone.py); **[estimate]** a float number that nothing certifies. A primed number is
an equation of [rhf-kgrid-3d.md](rhf-kgrid-3d.md) ("the grid note"). (6N), (7N) and (8N) are in [rhf-block-kpoint.md](rhf-block-kpoint.md)
("the block note"). No second reader has gone through this note yet.

**Result.** Everything but the strip (section 6) carries over to N bands and to any lattice. The proofs of the grid note use the cubic lattice only through a cell
volume, a covering radius, a complete list of short vectors, and the fact that the symmetries are orthogonal and map lattice and grid to
themselves. One bound gets sharper: Fourier coefficients that the symmetry forces to 0 may be left out of c_w (section 7.4). For hcp this makes c_w about 1.9 to
2.6 times smaller [estimate], and the published cost estimate for hcp did not use it.

## 1. Conventions and assumptions

### 1.1 Lattice and units

Λ is the lattice of the crystal with basis a_1, a_2, a_3, Λ* its reciprocal lattice with basis b_1, b_2, b_3, and a_i·b_j = 2π δ_ij. Ω is the
volume of the cell. A wave vector is a row z of three reciprocal coordinates: K = G + k has z = z_1 b_1 + z_2 b_2 + z_3 b_3, with G integer. For
a unit u > 0 let

    |K|² = u z A z',      A = (b_i·b_j / u).      (Z1)

**Units.** Lengths in bohr, energies in Ry, so T_K = |K|² in Ry. *Scaled* means: energies divided by u, wave vectors divided by √u. In
scaled units T_K = z A z' again without a factor. From here on |K|² = z A z' is scaled. A real vector R is scaled by √u the other way, so that k·R does not
change. With A⁻¹ the scaled length of R = n_1 a_1 + n_2 a_2 + n_3 a_3 is

    |R|² = 4π² n A⁻¹ n'.      (Z2)

The volume of a cell of Λ* is V_r = √(det A), and that of Λ is (2π)³/V_r, both scaled.

| quantity | unit | scaled value |
|---|---|---|
| H, M, w, a level, mu, nu, U, g, b, t, δ, e, l, ubar, Y, tau_o, A_f, R_box, D, τ | Ry | value / u |
| a, rel, beta, η·\|R\| | none | the same |
| k, h, η, R_1 | Ry^{1/2} | value / √u |
| kappa = 8π/(Ωu), with \|G\|² scaled | Ry | kappa / u |
| c_w | Ry^{−1/2} | value · √u |
| dual norm, alpha, B | Ry^{1/2} | value / √u |

All formulas of sections 3 to 8 hold with every quantity at its scaled value, kappa included. (Z11), (Z12), (Z19) and (Z27) then hold in Ry too, since both sides have the same unit. **A checker must not
mix the two:** either everything is scaled and the final sum is multiplied by u, or A_f, B and alpha are converted before the sum.

### 1.2 hcp

u = 4π²/a² with a² = 27.38 bohr², c/a = √(8/3), a_1 and a_2 at 120°, a_3 perpendicular to them. Then u = 1.4419, Ω = √2 a³ = 202.61, and

    z A z' = (4/3)(z_1² + z_1 z_2 + z_2²) + (3/8) z_3²,      n A⁻¹ n' = n_1² − n_1 n_2 + n_2² + (8/3) n_3²,      (Z3)
    det A = 1/2,     V_r = 1/√2.

*Proof.* b_1 and b_2 have length² (4/3) u and angle 60°, and |b_3|² = u a²/c² = (3/8) u. The product of the two matrices is 1. ∎ [tested]

The atoms are at ±(1/3, 2/3, 1/4). There are 24 operations (S, s): an integer matrix S and a flag s ∈ {0, 1} for the half translation a_3/2. They act by

    f(G S) = (−1)^{s G_3} f(G)      (Z4)

on the Fourier coefficients of every function with the symmetry. This is `GROUP` in [`kpoint.py`](../experiments/rhfhcp/kpoint.py), derived in
[hcp-helium-kpoint.md](hcp-helium-kpoint.md). Each S satisfies S A S' = A and is block diagonal, an integer 2 × 2 block and ±1 [tested]. If
G S = G and s G_3 is odd for some operation, then f(G) = 0. We call these G *forced zeros*. (0, 0, ±1) is one, and it is the shortest vector of Λ*.

For any crystal the text below needs a finite list of pairs (S, phase), S integer with S A S' = A and |phase| = 1, that form a group and leave
the external potential unchanged. No other property of the symmetry is used.

### 1.3 The operator, the grid and what is assumed

rho is the input density: real, with the symmetry, finitely many Fourier coefficients, rho_0 = 2N. H(k) = T + W on ℓ²(k + Λ*), T_K = |K|², and W is the
multiplication by the external plus the Hartree potential of rho, a finite sum as in the helium note. The dropped tail of the external
potential has norm at most τ. H_rat is H with rational coefficients, and |H − H_rat| ≤ δ.

The grid is k = (j_1/m_1, j_2/m_2, j_3/m_3), or this set moved by a fixed vector. < > is the mean over it. For hcp m_1 = m_2: the operations mix z_1 and z_2.
Unmoved, the grid is then invariant modulo Λ*, by the block form of S. One k from each orbit is enough, with the size of the orbit as weight. **The checker must prove that the list of orbits is
complete:** the weights add up to m_1² m_3 and the images are distinct.

[assumed], at every grid point k_0 (or at one from each orbit):

- **(A1)** a T − b ≤ H(k_0) for each pair (a, b) in use, 0 < a < 1. By (3)' it is enough to prove it at k = 0.
- **(A2)** exactly N levels of H(k_0) are ≤ U and the others are ≥ nu, with U < nu. One U and one nu hold for the whole grid. The tools are (7N) and (8N) with their
  conditions Γ > 0, UΓ − M − δΓ ≥ 0, F ≥ E and nu + δ in place of nu.
- **(A3)** N integer real columns X(k_0) in finitely many plane waves, Γ = X'X > 0, and numbers l ≤ sum of the N lowest levels, ubar ≥ Tr(Γ⁻¹ X'HX). These come from (6N), and
  both contain the ±Nδ.
- **(A4)** the statement (S) of section 6, for one real number mu with U < mu < nu, the same at all k.

X in (A2) and (A3) is the same matrix.

## 2. Covering radii

A number c *covers* a lattice if every point of space has a lattice point within c. If c covers it, every point of the Voronoi cell of
a lattice point p is within c of p. The proofs need only such an upper bound. The smallest one is the covering radius.

**Any lattice [proven].** Let p_1, p_2, p_3 be a basis and p_i° its Gram–Schmidt vectors. Then c² = ¼(|p_1°|² + |p_2°|² + |p_3°|²) covers it.      (Z5)

*Proof.* Subtract a multiple of p_3 so that the component along p_3° is at most ½|p_3°|. Then the same with p_2 and p_1, which do not change the
components already treated. ∎

**hcp [proven].** The smallest covering radii are

    Λ*:                                     c²   = 4/9 + 3/32 = 155/288,      (Z6)
    the lattice of the grid, b_i/m_i:       h²   = 4/(9 m_1²) + 3/(32 m_3²),      (Z7)
    the lattice m_1 a_1, m_1 a_2, m_3 a_3:  c_m² = 4π² (m_1²/3 + 2 m_3²/3).      (Z8)

*Proof.* Each lattice is an orthogonal product of a hexagonal lattice in the plane and a line lattice. Squared distances add, and so do their maxima. The plane is tiled by
equilateral triangles of side p with lattice points as corners. No point of a triangle is farther than its centre from the nearest corner, and the centre is at p/√3 from the nearest lattice point. On the line the largest distance is half the period. Here p² = 4/3, 4/(3 m_1²), 4π² m_1², and the periods squared are 3/8, 3/(8 m_3²),
4π² (8/3) m_3². ∎ [tested, in rational arithmetic]

So every real k is within h of a grid point. For fcc in the units of the grid note A = (3, −1, −1; −1, 3, −1; −1, −1, 3), V_r = 4 and c² = 5/4. In units of a_0/2 the
real lattice has volume 2 and covering radius 1. [tested]

## 3. The density of a trial state

**Formula [proven].** Let P~ be the orthogonal projector on the span of the columns x_1, …, x_N of X. Then P~ = X Γ⁻¹ X', and the density 2 P~(r, r), with 2 for spin, has the coefficients

    rho~_G = 2 sum_{i,j} (Γ⁻¹)_{ij} sum_K x_i(K+G) x_j(K),      rho~_0 = 2N.      (Z9)

*Proof.* X Γ⁻¹ X' is symmetric, its square is itself, and its range is that of X. The coefficient G of the density is 2 Tr(e^{−iG·r} P~), and e^{−iG·r} takes
the plane wave K + G to K. So it is 2 sum_K P~(K+G, K). For G = 0 this is 2 Tr(Γ⁻¹Γ) = 2N. ∎ [tested for N = 2 and 4 against orthonormal columns; with
the diagonal of Γ in place of Γ the test fails, though rho~_0 is right]

*Real and even.* Put c_ij(G) = sum_K x_i(K+G) x_j(K). The x are real, so rho~ is real. K → K − G gives c_ij(−G) = c_ji(G), and Γ⁻¹ is symmetric, so rho~_{−G} = rho~_G. For the
same reason

    rho~_G = 2 sum_i (Γ⁻¹)_ii c_ii(G) + 2 sum_{i<j} (Γ⁻¹)_ij (c_ij(G) + c_ij(−G)).      (Z10)

These are N(N+1)/2 integer convolutions. With Γ⁻¹ = adj Γ / det Γ everything is an integer over one denominator det Γ. rho~_0 = 2N exactly is a
good check in a checker, but as the test shows it does not detect a wrong Γ⁻¹.

**Averaging [proven].** Let (S, s) be an operation. The image of the trial state at k is a trial state at k S. Its density has the coefficients (−1)^{s G_3} rho~_G at G S. So the
mean over all operations, called rho~ again,

- is what one gets with the images as trial states at all points of the orbit, also when some operations fix k;
- needs only the signs in (Z4), although the images themselves have complex phases when k_3 is not an integer;
- is 0 at every forced zero.

*Proof.* The image has the coefficient e^{iπ s z_3} x(K) at K S, with z_3 = K_3 + k_3. In (Z9) the phases of K + G and K combine to e^{iπ s G_3} = (−1)^{s G_3}, and Γ does not change. If k S = k + G' for
a nontrivial operation, the images are several trial states at the same point; section 4 holds for each, hence for their mean. At a forced zero the images cancel in pairs under the operation that fixes G. ∎ [tested]

**Dual norm.** For real f with coefficients f_G, the norm (1)' is |f|² = kappa sum_{G≠0} |f_G|²/|G|². The operations keep |G| and |f_G|, so the
norm of the mean is at most the mean of the norms.

**Cutoff and rounding [proven].** Let 𝒮 be a finite set of orbits that contains the support of rho. Let r^ be rho~ on 𝒮, rounded once per orbit to
a multiple of 2^{−60} and carried over the orbit with the signs of (Z4), 0 at forced zeros. Then

    |rho~ − rho|  ≤  ( |r^ − rho|² + F² )^{1/2} + 2^{−61} ( kappa sum_{0≠G∈𝒮} 1/|G|² )^{1/2},      (Z11)
    F = < F_k >,    F_k² = kappa sum_{G ∉ 𝒮} |rho~_{k,G}|² / |G|².

*Proof.* The parts on 𝒮 and off 𝒮 are orthogonal. On 𝒮 the rounding changes each coefficient by at most 2^{−61}; use the triangle inequality. Off 𝒮 the norm
of a mean is at most the mean of the norms. ∎

F_k is an exact finite sum: the waves of X are finitely many, so rho~_{k,G} = 0 unless G is a difference of two of them. **The sum over i, j in (Z9) must be done
before the square.** A sum of squares over the pairs i, j is not a bound. F may also be replaced by <F_k²>^{1/2}, which is larger.

## 4. The error of the trial states

At a grid point put mu' = (nu + U)/2 and g = (nu − U)/2. For one pair (a, b) of (A1) and one t > 0 let

    M' = mu' + b,   Y = (g + M')/a,   beta = (Y + t)/g,   tau_o = (M' − g)/a + t,   e = ubar − l.

c_w is the constant of (4)' at this t: ‖(T+t)^{−1/2} w (T+t)^{−1/2}‖_HS ≤ c_w at the grid point, for every w in question (section 7.4).

**(9)' for N bands [proven].** Let P be the projector on the N lowest levels at the grid point and Q = P~ − P. For every such w, |2 Tr(wQ)| ≤ alpha_k, so the mean densities satisfy

    |rho~ − rho_P,grid|  ≤  alpha = < alpha_k >,      alpha_k = 2 c_w ( beta e + 2 sqrt(beta tau_o e) ).      (Z12)

*Proof.* Write J = |H − mu'| and 1−P = P⊥.

*Step 1.* Tr Q = 0, so e ≥ Tr(HP~) − Tr(HP) = Tr((H − mu')Q). Since H − mu' = J(P⊥ − P),

    e ≥ Tr(J P⊥QP⊥) − Tr(J PQP).

P⊥QP⊥ = P⊥P~P⊥ ≥ 0 and −PQP = P(1 − P~)P ≥ 0. So both terms are ≥ 0, and with |Q|_d := P⊥QP⊥ − PQP ≥ 0 we have Tr(J |Q|_d) ≤ e.

*Step 2, T + t ≤ beta J.* By (A1) aT ≤ H + b = (H − mu') + M' ≤ J + M'. For a unit vector put X = ⟨J⟩ ≥ g. Then ⟨T + t⟩/X ≤ ((X + M')/a + t)/X. This decreases in X, because
M' + at ≥ 0, and at X = g it is beta. *Why M' + at ≥ 0:* by (A1) H + b ≥ 0, and H has a level ≤ U = mu' − g. So M' − g ≥ 0. In particular M' ≥ g > 0 and tau_o ≥ t > 0.

*Step 3, T + t ≤ tau_o on ran P.* There H ≤ mu' − g, so a⟨T⟩ ≤ M' − g.

*Step 4, diagonal blocks.* With w~ = (T+t)^{−1/2} w (T+t)^{−1/2}, an operator norm at most c_w,
|Tr(w (P⊥QP⊥ + PQP))| ≤ c_w Tr((T+t)|Q|_d) ≤ c_w beta Tr(J|Q|_d) ≤ c_w beta e.

*Step 5, off-diagonal blocks.* Let Z = P⊥P~P. The two blocks are Z and Z*, and w is self-adjoint, so they give 2 Re Tr(wZ). As P~PP~ ≤ P~, ZZ* ≤ P⊥P~P⊥ = P⊥QP⊥, and Tr(Z*JZ) ≤ e by step 1. So
‖(T+t)^{1/2}Z‖_HS² ≤ beta e. Further Z = ZP and ‖P(T+t)^{1/2}‖² ≤ tau_o in the *operator* norm by step 3. Hence
‖(T+t)^{1/2} Z (T+t)^{1/2}‖_HS ≤ sqrt(beta e tau_o), and |2 Re Tr(wZ)| ≤ 2 c_w sqrt(beta tau_o e) by Cauchy–Schwarz in the HS norm.

*Step 6.* Spin gives the outer 2. The images under the operations satisfy the same bound, and so does the mean. ∎ [tested on random matrices, N = 1, 2, 4, against the
worst w; without the square root the inequality fails]

**No N appears, as we expected [proven].** The place where one could enter is ‖P(T+t)^{1/2}‖. Its HS norm would bring √N; the operator norm does not. N is hidden
only in e, the error of a sum of N levels.

**mu' is not the common mu [proven].** The proof uses the levels at this one grid point only, and mu' only has to lie between the N lowest and the
others. So U, nu, a, b, t may even differ from one grid point to the next here. This is not so in sections 7 and 8.

Since e → alpha_k is concave, alpha ≤ 2c_w(beta <e> + 2 sqrt(beta tau_o <e>)) if the constants are common. The mean in (Z12) is the smaller number. The sharper form (10)' is not treated here.

## 5. All directions from finitely many

For a real vector ε write ε_i = b_i·ε (scaled). Then K·ε = z_1 ε_1 + z_2 ε_2 + z_3 ε_3, and

    |ε|² = (ε_1, ε_2, ε_3) A⁻¹ (ε_1, ε_2, ε_3)'.      (Z13)

So an operator that is linear in ε, such as D·ε, has integer or rational entries for rational ε_i. Below ε is identified with (ε_1, ε_2, ε_3).

**Triangles [proven].** Let v_1, …, v_q ∈ ℚ³, and let 𝒯 be a nonempty finite list of ordered triples of them such that

- **(T1)** for each triple (p, q, r) of 𝒯 and each of its directed edges (p,q), (q,r), (r,p), the reversed edge belongs to a triple of 𝒯;
- **(T2)** det(p, q, r) > 0 for each triple;
- **(T3)** the solution n of n·p = n·q = n·r = 1 satisfies n A n' ≤ 1.

Then every ε with |ε| ≤ 1 is c_1 p + c_2 q + c_3 r for some triple, with c_i ≥ 0 and c_1 + c_2 + c_3 ≤ 1.      (Z14)

*Proof.* *The cones cover space.* Let C be the union of the cones {c_1 p + c_2 q + c_3 r : c_i ≥ 0}, cut with the unit sphere. C is closed and has interior points. Take a point of C that is
not on a ray of a v_i. If it is inside a cone, C contains a neighbourhood. Otherwise it is αp + βq with α, β > 0 for some edge (p, q) of a triple (p, q, r). By
(T1) there is a triple with the edge (q, p) and a third vertex r'. By (T2) det(p, q, r) > 0 and det(p, q, r') < 0, so r and r' are on different sides of the plane of p and q. The two cones
together contain a neighbourhood. So C is open and closed in the sphere without finitely many points. This set is connected, so C contains it. C is closed, so it is the whole sphere.

*The coefficients.* For ε = c_1 p + c_2 q + c_3 r the sum of the c_i is n·ε ≤ (n A n')^{1/2} (ε A⁻¹ ε')^{1/2} ≤ 1. ∎

**Use [proven].** Let Q(ε) = ε_1 Q_1 + ε_2 Q_2 + ε_3 Q_3 with self-adjoint matrices Q_i, and P_0 ≥ 0. If P_0 + Q(v_i) ≥ 0 at each vertex, then P_0 + Q(ε) ≥ 0 for all |ε| ≤ 1.      (Z15)

*Proof.* P_0 + Q(ε) = sum c_i (P_0 + Q(v_i)) + (1 − sum c_i) P_0. ∎

P_0 ≥ 0 is needed because the sum of the c_i may be less than 1. It follows from the hypothesis if with v also −v is a vertex. Then P_0 ± Q(v_i) ≥ 0. In the same way |Q(ε)| ≤ max_i |Q(v_i)| in norm. For a ball of radius η use η v_i.

**The list for hcp [proven, in rational arithmetic; tested].** Six vectors and their negatives, v_{−i} = −v_i:

    8 v_1 = (6, 0, 5)       8 v_2 = (0, 6, 5)       8 v_3 = (−6, −6, 5)
    8 v_4 = (−10, 0, 1)     8 v_5 = (0, −10, 1)     8 v_6 = (10, 10, 1)      (Z16)

Twenty triples: the ten below, and for each (p, q, r) also (−p, −r, −q).

| triples | n of the first | n A n' |
|---|---|---|
| (1, 2, 3) | (0, 0, 8/5) | 24/25 |
| (1, 6, 2), (1, 3, 5), (2, 4, 3) | (16, 16, 56)/47 | 2200/2209 |
| (1, 5, −4), (1, −4, 6), (2, −5, 4), (2, 6, −5), (3, 4, −6), (3, −6, 5) | (30, −26, 20)/35 | 3634/3675 |

(T1) and (T2) are read off. (T3) is the last column. By (Z3) |v_i|² = 77/48 for all i, so |v_i| < 1.2666. The
threefold rotation (ε_1, ε_2, ε_3) → (−ε_2, ε_1 − ε_2, ε_3) permutes the list. It is an icosahedron, slightly deformed to have small
rational vertices. The regular one would need length 1.2584 [estimate], so little is lost. The test shows that the list is refused with one triple left out, with all vertices
shortened by 1 %, and for the fcc metric. A list with more vertices is possible, with length nearer to 1 and more matrices to test.

The vertices need not lie on the surface of a scaled cube. A cut of that surface into triangles is one way to get (T1) and (T2).

## 6. The strip

**This section is left open on purpose. The block form of the strip bound is being worked on separately and will be put here.** Nothing below is a statement of that
bound. Section 7 uses only its conclusion, as a hypothesis:

**(S) [assumed].** Fix η > 0, rel ≥ 0, t > 0 and a real mu. For every grid point k_0, all real x with |x| ≤ h, all real y with |y| ≤ η, every w as in section 7.4 and every
complex c with |c| c_w ≤ rel, the operator H(k_0 + x + iy) + c w has no spectrum on Re z = mu and exactly N eigenvalues, with algebraic multiplicity, to the left of it.

## 7. The k-grid

### 7.1 The box

**(6)' for a general lattice [proven].** Assume (A1), |x| ≤ h, |y| ≤ η, |c| c_w ≤ rel, and put a' = a − rel > 0, M = mu + b and R_1 = (h + sqrt(h² + a'(M + η² + rel t)))/a'. Every eigenvalue ω of H(k_0 + x + iy) + c w with Re ω ≤ mu satisfies

    −b − η² − rel t − h²/a'  ≤  Re ω  ≤  mu,      |Im ω|  ≤  2ηR_1 + 2hη + rel(R_1² + t).      (Z17)

R_box is half the diagonal of this rectangle.

*Proof.* Let u be a unit eigenvector and K = ⟨T⟩ at k_0. H(k_0 + ζ) = H(k_0) + 2ζ·D + ζ·ζ with D the wave vector at k_0. By (4)' |c⟨w⟩| ≤ rel(K + t). |⟨D⟩| ≤ √K, and Re ζ·ζ ≥ −η². So
mu ≥ Re ω ≥ aK − b − 2h√K − η² − rel(K + t). This gives √K ≤ R_1, and the least value of a'K − 2h√K is −h²/a'. The imaginary part is 2y·⟨D⟩ + 2x·y + Im(c⟨w⟩). ∎

*Where the lattice enters:* only through h. c_w is needed at grid points only. The box is for one eigenvalue, so N does not enter. It must be the **same** rectangle at all k, because its centre must drop out below. So a, b, t, η, rel and mu are common to the grid.

### 7.2 Aliasing

Let Λ_m be the lattice with basis m_1 a_1, m_2 a_2, m_3 a_3, and S(η) = sum over 0 ≠ R ∈ Λ_m of e^{−η|R|}. Let f(k) be the sum of the N lowest levels of H(k), and P(k) their projector.

**(7)' and (8)' [proven, given (S)].**

    |<f> − ∫f|  ≤  A_f = N R_box(η_F) S(η_F),      with rel = 0,      (Z18)
    |<Tr(wP)> − ∫Tr(wP)|  ≤  B = (c_w/rel) N R_box(η_B) S(η_B),      with rel > 0,      (Z19)

for every w of section 7.4. ∫ is the mean over the zone. Each has its own η, a, b, t; the mu is the same. (Z19) says that the dual norm of the density of one spin has a grid error of at most B.

*Proof.* Let f_c(k) be the sum of the N eigenvalues of H(k) + c w to the left of mu. Every real k is within h of a grid point, so by (S) f_c is defined for all k = x + iy with |y| ≤ η. Take a rectangle with its right side on Re z = mu and the other sides just outside the box of (Z17). There is no spectrum on its
boundary, and the N eigenvalues are inside. So f_c is the trace of a Riesz integral of rank N, analytic in k and in c. The levels at k + G are those at k, for G ∈ Λ*. So f_c is periodic, f_c(k) = sum_{R∈Λ} f_c^(R) e^{ik·R}. For R ≠ 0 shift the contour by
iη R/|R|. A constant has no coefficient at R ≠ 0, so subtract N times the centre of the box. This gives |f_c^(R)| ≤ N R_box e^{−η|R|}.

The mean of e^{ik·R} over the grid, R = sum n_i a_i, is 0 unless m_i divides n_i for each i, that is unless R ∈ Λ_m. Then it has modulus 1, also for a moved grid. This proves (Z18), with c = 0.

d/dc f_c at c = 0 is Tr(wP(k)). The coefficient f_c^(R) is analytic for |c| < rel/c_w and bounded there, so Cauchy's estimate gives |d/dc f_c^(R)| ≤ (c_w/rel) N R_box e^{−η|R|} at c = 0. Sum over Λ_m. ∎

*Where the lattice enters:* only the aliasing lattice. For the cubic grid Λ_m = mΛ, and m could be put into the exponent. For m_1 ≠ m_3 it cannot. The bound is the same for every w, so no sum over G is needed, as in the grid note. The factor N comes from the N eigenvalues, each in the box.

### 7.3 The tail of S

**(14)' for a general lattice [proven].** Let 𝓛 be any lattice with cell volume V, covered by c. For η > 0 and r ≥ c, with ρ = r − c,

    sum_{R∈𝓛, |R| > r} e^{−η|R|}  ≤  (4π/V) e^{ηc} ∫_ρ^∞ x² e^{−ηx} dx  =  (4π/V) e^{η(c−ρ)} (ρ²/η + 2ρ/η² + 2/η³).      (Z20)

*Proof.* For y in the Voronoi cell of R, |R| ≥ |y| − c and |y| ≥ |R| − c > ρ. So e^{−η|R|} ≤ e^{ηc} e^{−η|y|} on the cell. The cells are disjoint, have volume V and lie in |y| > ρ. Integrate. ∎

*What was cubic:* V = 2 and c = 1, in units of a_0/2. With these (Z20) is (14)', with the factor 2π. For hcp and Λ_m

    V_m = (2π)³ √2 m_1² m_3,     c_m of (Z8),     |R|² = 4π² (m_1²(n_1² − n_1n_2 + n_2²) + (8/3) m_3² n_3²).      (Z21)

The rest is an explicit sum over 0 < |R| ≤ r. As n_1² − n_1n_2 + n_2² ≥ (3/4) n_i² for i = 1, 2, the list is complete if it runs over |n_1|, |n_2| ≤ r/(√3 π m_1) and |n_3| ≤ (r/2πm_3)(3/8)^{1/2}. V may be replaced by a lower bound and
c by an upper bound: the right side of (Z20) is e^{ηc}∫_{r−c}, which grows with c. [tested against direct sums, for fcc and for hcp with (1, 1) and (41, 24): twice the volume or c = 0 fails]

### 7.4 c_w

**Which w [proven].** In (Z12) and (Z19) it is enough to take w with the symmetry (Z4), so w_G = 0 at the forced zeros.

*Proof.* The norms wanted are those of rho~ − rho_P,grid and rho_P,grid − rho_P. All three densities have the symmetry: rho~ by averaging, and the other two because W has it and the grid and the zone are
invariant. For such a difference f, and w̄ the mean of w over the operations, Σ conj(f_G) w_G = Σ conj(f_G) w̄_G, and the norm of w̄ is at most that of w. So the supremum in (1)' is the same over symmetric w. ∎

Let 𝒵 be the set of forced zeros and L_k(G) = sum_{K∈k+Λ*} 1/((|K|² + t)(|K+G|² + t)). For symmetric w in the unit ball of (1)' the squared HS norm in (4)' is sum_G |w_G|² L_k(G). So (4)' holds with

    c_w² = kappa · max over grid points k and 0 ≠ G ∉ 𝒵 of L_k(G)/|G|².      (Z22)

If one does not want to use the symmetry, 𝒵 = ∅ is right as well. (S) must then be used for the same class of w.

**(12)' for a general lattice [proven].** Let c cover Λ*, k real, G ∈ Λ*, c' = c + |G| and s = r − 2c − |G| > 0. Then

    sum_{K∈k+Λ*, |K| > r} 1/((|K|² + t)(|K+G|² + t))  ≤  (4π/V_r) (1/s + c'/s² + c'²/(3s³)).      (Z23)

*Proof.* Drop t. For y in the Voronoi cell of K (that of the lattice moved by k), |K| ≥ |y| − c ≥ |y| − c' and |K+G| ≥ |y| − c'. Further |y| > r − c = s + c' > c'. So the term is at most (|y| − c')^{−4} on the cell. The cells lie in |y| > r − c. So the
sum is at most (4π/V_r) ∫_{r−c}^∞ x²(x − c')^{−4} dx = (4π/V_r) ∫_s^∞ (v + c')² v^{−4} dv. ∎

*What was cubic:* V_r = 4, which gave π, and c = √5/2. In Ry the factor is 1/u² more, and the |K|, |G|, r, s stay scaled. [tested for fcc and hcp; twice the volume fails]

**(13)' for a general lattice [proven].** Let U_k(G) be the finite sum over |K| ≤ r plus the right side of (Z23). Let g_0 > 0 and let 𝒢 be a list such that every G with 0 < |G|² < g_0 and G ∉ 𝒵 is in 𝒢 ∪ −𝒢. For one k from each orbit put

    c_k² = kappa · max( max_{G∈𝒢} U_k(G)/|G|²,  U_k(0)/g_0 ).      (Z24)

Then c_w = max_k c_k satisfies (Z22).

*Proof.* For |G|² ≥ g_0, L_k(G) ≤ L_k(0) by Cauchy–Schwarz over K. For the others L_k(−G) = L_k(G) by K → K + G. For another point k' = kS + G' of the orbit, L_{k'}(G) = L_{kS}(G) = L_k(G S⁻¹), because S keeps |·| and maps
Λ* to itself. G S⁻¹ is a forced zero only if G is one: if S_0 fixes G S⁻¹ with sign −1, then S⁻¹S_0S fixes G, with the product of the signs, −1. ∎

*What was cubic:* the list, its bound 8, and the completeness by |G|² mod 8. The symmetry step uses only S A S' = A. *For hcp* g_0 = 4 is possible: z_1² + z_1z_2 + z_2² ≥ (3/4)z_i², so
|G|² < 4 gives |z_1|, |z_2| < 2 and |z_3| < 3.27. In this box there are 36 vectors with 0 < |G|² < 4, 18 up to sign [tested]:

| \|G\|² | 3/8 | 4/3 | 3/2 | 41/24 | 17/6 | 27/8 |
|---|---|---|---|---|---|---|
| for example | (0,0,1) | (1,0,0) | (0,0,2) | (1,0,1) | (1,0,2) | (0,0,3) |
| vectors | 2 | 6 | 2 | 12 | 12 | 2 |
| forced zero | yes | no | no | no | no | yes |

So 16 pairs ±G remain, with |G|² ≥ 4/3 in place of 3/8.

**What this gains [estimate].** The largest L_k(G)/|G|² over six k-points, by plain float sums without the tail:

| t (scaled) | all G | without forced zeros | ratio of c_w |
|---|---|---|---|
| 0.1 | 162.7 | 24.6 | 2.57 |
| 0.5 | 50.3 | 12.0 | 2.04 |
| 1 | 34.3 | 8.9 | 1.96 |
| 3 | 19.1 | 5.2 | 1.91 |

alpha and B are proportional to c_w. The estimate of 22 CPU-hours in [hcp-helium-kpoint.md](hcp-helium-kpoint.md) used the maximum over all G. How much the grid and the cutoffs shrink has not been computed.

## 8. The sum

Let E_inf be the energy per cell of the infinite crystal in reduced Hartree–Fock, the infimum over 0 ≤ γ_k ≤ 1 with ∫Tr γ_k = N, two electrons in each
orbital, as in section 1 of the grid note. D(f, f) = |f|².

**(2)' for N bands [proven].** If there is one real mu such that at every real k exactly N levels of H(k) lie below mu and none equals mu, then, without the tail τ,

    2∫f − ½D(rho, rho)  ≤  E_inf  ≤  2∫f − ½D(rho, rho) + ½|rho_P − rho|².      (Z25)

*Proof.* The Hartree potential of rho is linear in rho, so for each admissible γ with density rho_γ

    E(γ) = 2∫Tr(H γ_k) − ½D(rho, rho) + ½|rho_γ − rho|².      (Z26)

∫Tr(Hγ_k) = mu N + ∫Tr((H(k) − mu)γ_k) ≥ mu N + ∫Tr((H(k) − mu)P(k)) = ∫f. The last term of (Z26) is ≥ 0. This is the lower bound, and γ = P is the upper one. ∎

**Why one mu for all k [proven].** The constraint fixes only the integral of Tr γ_k. With a mu(k) that depends on k, the term ∫mu(k) Tr γ_k would not be the same for all γ. The bands of two k-points can then overlap in energy, and moving
electrons from one k to the other may lower the energy. A gap at each k is not enough. Therefore U < mu < nu with one mu for the whole grid. (S) with c = 0 and y = 0 carries it from the grid to every real k.

**The result [proven, given (A1) to (A4)].**

    2<l> − 2A_f − ½D(rho, rho) − 2Nτ  ≤  E_inf  ≤  2<ubar> + 2A_f − ½D(rho, rho) + ½( |rho~ − rho| + alpha + 2B )² + 2Nτ,      (Z27)

    width = 2<e> + 4A_f + ½( |rho~ − rho| + alpha + 2B )² + 4Nτ.

*Proof.* l ≤ f ≤ ubar at each grid point, and (Z18) for the integral. For the density rho_P − rho = (rho_P − rho_P,grid) + (rho_P,grid − rho~) + (rho~ − rho). The norms are at most 2B by (Z19), with the 2 for spin, alpha by (Z12), and
(Z11). *The tail:* leaving out a potential of norm ≤ τ changes E(γ) by at most τ times the number of electrons 2N, for each γ, hence also the infimum. ∎

**The factors, in one place.**

| term | N | 2 |
|---|---|---|
| l, ubar, e | sums of N levels; ±Nδ is inside | the 2 of 2<l> is spin |
| A_f | factor N inside | spin outside: 2A_f, and 4A_f in the width |
| B | factor N inside | spin outside: 2B |
| alpha | none | spin is **inside** alpha; the inner 2 is for two off-diagonal blocks |
| rho~ | rho~_0 = 2N | spin inside |
| tail | 2N electrons | 2Nτ on each side, 4Nτ of width: 8τ for hcp |

(Z27) is in Ry. With scaled numbers from sections 4 and 7 multiply A_f, e, l, ubar and D by u, and |·|, alpha and B by √u (section 1.1).

For N = 1, V_r = 4, c² = 5/4 and 𝒵 = ∅ all this is (11)' with the tail of the helium note.

## 9. What a checker must refuse

- another X in the count than in l, ubar and the density;
- mu, a, b, η, rel or t that differ between k-points within one use of (Z17) to (Z19), or U ≥ mu or mu ≥ nu at some k;
- F < E or Γ not positive in the block bounds;
- an orbit of k missing, or weights that do not add up to m_1² m_3; m_1 ≠ m_2 for hcp with the 24 operations;
- a triple left out, or one with det ≤ 0 or n A n' > 1;
- rel ≥ a, r < c_m in (Z20), s ≤ 0 in (Z23), or a list 𝒢 that is not proven complete below g_0;
- a forced zero left out of 𝒢 when rho, the operations or the averaging of rho~ do not have that symmetry exactly;
- scaled and unscaled numbers in one sum.

## 10. Open, and least certain

1. (S), the strip for N bands: section 6.
2. The gain of section 7.4 is new and matters for the cost. Its proof is short, but it changes the class of w in every place where c_w is used, (S) included. A second reader should start there.
3. The gain is a float number. The hcp estimate should be repeated with (Z22) before a grid is chosen.
